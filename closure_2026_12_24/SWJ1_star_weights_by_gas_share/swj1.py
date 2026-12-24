"""SWJ1: are the listed star masses too heavy in step with gas share, when the stars are weighed by their motions? Rules: FROZEN_CRITERIA.md
python3 -W ignore -B swj1.py plant   made-up stars only -> swj1_plant.out | read -> swj1_read.out, .json (refuses unless the rules are committed)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, subprocess, time; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); import numpy as np
T = dict(np.load(os.path.join(REPO, "_external_data", "swj1", "table.npz"))); J = json.load(open(os.path.join(REPO, "closure_2026_12_22", "GSH1_gas_share_of_equal_discs", "gsh1_width.json"))); MID = np.poly1d(J["mid"]); L10 = np.log10; HE = math.log10(1.33); GN = 4.30091e-6; A0 = dict(canonical=2888.307771, alt=3490.54384); OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
share = lambda ms, mg: mg - ms - MID(np.clip(L10(10 ** ms + 10 ** mg), 8.5, 11.5))
def gas_inside(mhi, r):
    """share of the hydrogen inside r kpc: exponential disc with 1 Msun/pc2 at the radius of the size-mass relation (Wang et al. 2016)"""
    R = 10 ** (.506 * mhi - 3.293) / 2; lo, hi = R / 12, R / 1.7937                                      # h below R / 1.79 keeps the falling branch
    f = lambda h: L10(10 ** mhi / (2 * np.pi * h * h * 1e6)) - R / h / math.log(10)
    for _ in range(40): m = (lo + hi) / 2; up = f(m) > 0; hi = np.where(up, m, hi); lo = np.where(up, lo, m)
    y = r / ((lo + hi) / 2); return 1 - (1 + y) * np.exp(-y)
def weigh(t, a0, h=4, gi=1., h2=0., halo=False):
    """log star mass by motion: twice the stars inside the half-light sphere; the law's own pull and the gas inside taken off"""
    M, r = 10 ** t[f"M{h}"], t[f"r{h}"]; g = GN * M / r ** 2; b = M * (1 - t["fdm"]) if halo else M * g / (g + a0); s = b - gi * 1.33 * 10 ** t["mhi"] * gas_inside(t["mhi"], r); x = share(t["msS"], t["mhi"] + HE); s = s / (1 + h2 * 10 ** (.5 * x)); return np.where(s > .1 * b, L10(np.maximum(2 * s, 1)), np.nan)
def pick(n=(0, 2.5), ba=(.2, .77), q=1, z=.01, src=None, re=0, lam=0):
    k = T["uniq"] & np.isfinite(T["msS"]) & (T["src"] > 0) & (T["qual"] >= q) & (T["n"] > n[0]) & (T["n"] < n[1]) & (T["ba"] > ba[0]) & (T["ba"] < ba[1]) & (T["z"] > z) & (T["re"] > re) & (T["lam"] > lam)
    if src: k &= T["src"] == src
    mb = L10(10 ** T["msS"] + 1.33 * 10 ** T["mhi"]); k &= (mb > 9.5) & (mb < 11.4); return {a: b[k] for a, b in T.items()}
def beta(y, x, mb, w0=None, step=.25, need=10, extra=None):
    """GSH1's robust slope of y on x: own level per mass step, one slope with mass inside the steps; also the scatter left"""
    j = np.floor((mb - 9) / step).astype(int); j -= j.min(); n = np.bincount(j); k = n[j] >= need; w0 = np.ones(len(y)) if w0 is None else w0; X = [x, mb] + ([extra] if extra is not None else []); y, j, w0 = y[k], j[k], w0[k]; X = [a[k] for a in X]; w = w0.copy(); p = np.zeros(len(X))
    for _ in range(25):
        c = np.maximum(np.bincount(j, w), 1e-12); q = lambda a: a - (np.bincount(j, w * a) / c)[j]; A = np.stack([q(a) for a in X], 1); yy = q(y); new = np.linalg.solve((A.T * w) @ A, (A.T * w) @ yy); r = yy - A @ new; u = w0 > 0; sc = 1.4826 * np.median(abs(r[u])); w = w0 * np.minimum(1, 1.5 * sc / np.maximum(abs(r), 1e-9))
        if abs(new - p).max() < 1e-6: break
        p = new
    return float(new[0]), float(sc)
def two(L, W, mg, w=None, extra=None):
    """k read twice: x from the listed mass (its random errors push k down) and x from the weighed mass (its errors push k up)"""
    d = L - W; W2 = W + np.median(d); a, s = beta(d, share(L, mg), L10(10 ** L + 10 ** mg), w, extra=extra); b, _ = beta(d, share(W2, mg), L10(10 ** W2 + 10 ** mg), w, extra=extra); return a, b, s
def mock(L, mg, eg, k, f, tot, rng):
    """made-up galaxies: true stars from the listed ones with their random error taken out of the spread, then listed = true + k x + error f, weighed = true + the rest of the error"""
    c = np.polyfit(mg, L, 2); r = L - np.polyval(c, mg); se, sd = tot * math.sqrt(f), tot * math.sqrt(1 - f); Q = np.polyval(c, mg) + r * math.sqrt(max(1 - se ** 2 / np.var(r), .1)); S = Q
    for _ in range(25): S = Q - k * share(S, mg)
    return Q + rng.normal(0, se, len(L)), S + rng.normal(0, sd, len(L)), mg + rng.normal(0, 1, len(L)) * eg
KG, FG = np.array([-.2, .1, .4]), np.array([.02, .2, .4, .6, .8, .98])
def surface(L, mg, eg, tot, rng, n=24):
    s = np.zeros((3, 6, 3))
    for a, k in enumerate(KG):
        for b, f in enumerate(FG): s[a, b] = np.mean([two(*mock(L, mg, eg, k, f, tot, rng)) for _ in range(n)], 0)
    return s
FF, KK = np.linspace(0, 1, 101), np.linspace(-1, 1.2, 441)
def solve(S, a, b):
    """k and the listed masses' share f of the scatter that give both readings; also the scatter that sky would show"""
    M = []
    for c in range(3):
        F = np.array([np.interp(FF, FG, S[i, :, c]) for i in range(3)]); p = np.polyfit(KG, F, 2 if c < 2 else 1); M.append(sum(p[-1 - q][:, None] * KK ** q for q in range(len(p))))
    q = (M[0] - a) ** 2 + (M[1] - b) ** 2; m, n = np.unravel_index(np.argmin(np.where((KK > -.6) & (KK < .9), q, 9)), q.shape); return float(KK[n]), float(FF[m]), float(q[m, n] ** .5), float(M[2][m, n])
def tuned(L, mg, eg, a, b, s, rng, n):
    """surface at the size of random error that gives the scatter seen"""
    tot = s
    for _ in range(3): S = surface(L, mg, eg, tot, rng, n); tot = tot * s / solve(S, a, b)[3]
    return surface(L, mg, eg, tot, rng, n), tot
def reading(t, a0, rng, nb=0, extra=None, n=24, **kw):
    W = weigh(t, a0, **{a: b for a, b in kw.items() if a != "light"}); L, mg = t["msS"], t["mhi"] + HE
    if kw.get("light"): W = W - t["Lm"] + (t["msS"] - LC(t))
    g = np.isfinite(W) & np.isfinite(L); d = L - W; g &= abs(d - np.nanmedian(d[g])) < .8; L, W, mg, eg, ex = L[g], W[g], mg[g], np.nan_to_num(t["emhi"][g], nan=.06), None if extra is None else extra[g]
    a, b, s = two(L, W, mg, extra=ex); S, tot = tuned(L, mg, eg, a, b, s, rng, n); k, f, miss, _ = solve(S, a, b); o = dict(tot=tot, n=int(g.sum()), lost=int((~g).sum()), kL=a, kW=b, scatter=s, k=k, f=f, miss=miss, level=float(np.median(L - W)), S=S)
    if nb: N = len(L); B = np.array([[*r[:2], *solve(S, *r[:2])[:2]] for r in (two(L, W, mg, np.bincount(rng.integers(0, N, N), minlength=N).astype(float), extra=ex) for _ in range(nb))]); o["boot"] = B.std(0).tolist(); o["q"] = np.percentile(B[:, 2], [16, 50, 84]).tolist()
    return o
C0, C1 = (json.load(open(os.path.join(REPO, "closure_2026_12_22", "APF1_apertif_fresh_outer_speeds", "apf1_light.json")))["fr"][a] for a in ("c0", "c1")); LC = lambda t: C0 + C1 * (np.clip(t["gr"], -.3, 1.6) - .6)
METHOD = {"JAM table 5, spherical": dict(h=5), "JAM table 2, mass follows light": dict(h=2), "no gas inside": dict(gi=0.), "twice the gas inside": dict(gi=2.), "molecular gas a tenth of the stars": dict(h2=.1), "JAM's own halo taken off, not the law's pull": dict(halo=True), "mass per light only": dict(light=True)}
SAMPLE = {"best JAM quality": dict(q=3), "b/a .3 to .65": dict(ba=(.3, .65)), "Sersic n to 4, fast turning": dict(n=(0, 4), lam=.5), "Sersic n below 1.5": dict(n=(0, 1.5)), "HI-MaNGA hydrogen only": dict(src=1), "FASHI hydrogen only": dict(src=2), "half-light radius above 5 arcsec": dict(re=5), "beyond z .025": dict(z=.025)}
if __name__ == "__main__":
    m = sys.argv[1]; t0 = time.time(); rng = np.random.default_rng(20261224); t = pick(); eg = np.nan_to_num(t["emhi"], nan=.06); mg = t["mhi"] + HE; P(f"SWJ1 {m}: {len(mg)} discs; spread of x (listed) {np.std(share(t['msS'], mg)):.3f}")
    if m == "plant":
        P("MADE-UP STARS ONLY. planted k and error of the listed / weighed mass (dex); mean of 30 skies and spread of one sky")
        for k, e, d in ((0, .10, .12), (0, .15, .12), (0, .10, .20), (.3, .10, .12), (.3, .15, .12), (.15, .12, .20), (-.2, .12, .12)):
            tot = math.hypot(e, d); r = []
            for _ in range(30): L, W, g = mock(t["msS"], mg, eg, k, e * e / tot ** 2, tot, rng); a, b, s = two(L, W, g); r.append((a, b, s, L, W, g))
            S, _ = tuned(r[0][3], r[0][5], eg, *(float(np.mean([q[c] for q in r])) for c in range(3)), rng, 12); q = np.array([(a[0], a[1], *solve(S, a[0], a[1])[:2]) for a in r]); P(f"  k {k:+.2f}, errors {e:.2f} / {d:.2f}: listed x reads {q[:, 0].mean():+.3f}, weighed x {q[:, 1].mean():+.3f}, joined {q[:, 2].mean():+.3f} +- {q[:, 2].std():.3f} (listed share of scatter {q[:, 3].mean():.2f}, planted {e * e / tot ** 2:.2f})")
    else:
        q = lambda *a: subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True).stdout.strip()
        if not q("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md") or q("status", "--porcelain", "--", "FROZEN_CRITERIA.md"): raise SystemExit("rules not committed")
        R = {}; N = json.load(open(os.path.join(HERE, "swj1_needs.json")))
        for ft, a0 in A0.items():
            o = reading(t, a0, rng, nb=300); M = {}; P(f"== {ft}: {o['n']} discs ({o['lost']} dropped); listed less weighed, middle {o['level']:+.3f} dex, scatter {o['scatter']:.3f}"); P(f"   k with listed x {o['kL']:+.3f} +- {o['boot'][0]:.3f} (pushed down), with weighed x {o['kW']:+.3f} +- {o['boot'][1]:.3f} (pushed up); joined k = {o['k']:+.3f} +- {o['boot'][2]:.3f} (16, 50, 84 per cent {np.round(o['q'], 3)}), listed share of scatter {o['f']:.2f} (listed error {o['tot'] * o['f'] ** .5:.3f}, weighed {o['tot'] * (1 - o['f']) ** .5:.3f}), left over {o['miss']:.3f}")
            for lab, kw in METHOD.items(): M[lab] = r = reading(t, a0, rng, n=10, **kw); P(f"   {lab:44s} n {r['n']:4d} listed {r['kL']:+.3f} weighed {r['kW']:+.3f} joined {r['k']:+.3f}")
            sy = (max(r["k"] for r in M.values()) - min(r["k"] for r in M.values())) / 2; sy = math.hypot(sy, .04); e = math.hypot(o["boot"][2], sy); k = o["k"]
            for lab, kw in SAMPLE.items(): u = pick(**kw); r = reading(u, a0, rng, nb=60, n=10); M[lab] = r; P(f"   {lab:44s} n {r['n']:4d} listed {r['kL']:+.3f} weighed {r['kW']:+.3f} joined {r['k']:+.3f} +- {r['boot'][2]:.3f}")
            r = reading(t, a0, rng, n=10, extra=t["gr"]); M["with a slope on colour"] = r; P(f"   {'with a slope on colour (shown, no word)':44s} n {r['n']:4d} listed {r['kL']:+.3f} weighed {r['kW']:+.3f} joined {r['k']:+.3f}")
            k1 = N[ft + "_k1"]; k2 = .41; P(f"   k = {k:+.3f} +- {e:.3f} (chance {o['boot'][2]:.3f}, method {sy:.3f}); needed: discs {k1:.2f} +- .15, companions {k2:.2f} +- .10")
            def word(k, e): c = abs(k - k1) <= 2 * math.hypot(e, .15) and abs(k - k2) <= 2 * math.hypot(e, .10) and k > 2 * e; return "STAR MASSES CARRY IT" if c and k < .11 else "STAR MASSES CARRY A PART" if k > 2 * e else "STAR MASSES DO NOT" if k + 2 * e < .155 else "CANNOT TELL"
            w = word(k, e); ch = [a for a, r in M.items() if a != "with a slope on colour" and word(r["k"], math.hypot(r["boot"][2], sy) if "boot" in r else e) != w]; P(f"   WORD {ft}: {w}" + (f", FRAGILE ({'; '.join(ch)})" if ch else "")); P(f"   discs: the law's slope {N[ft][1]:+.3f} becomes {np.interp(k, N['ks'], N[ft]):+.3f}; explained: discs {100 * (1 - np.interp(k, N['ks'], N[ft]) / N[ft][1]):.0f} per cent, companions {100 * .18 * k / .074:.0f} per cent; companions: the law reads {.015 - .18 * k:+.3f} (seen -0.059 +- .017); SPARC edge less inside -0.050 becomes {-.050 - .165 * k:+.3f}"); R[ft] = dict(k=k, e=e, sys=sy, main={a: b for a, b in o.items() if a != "S"}, rows={a: {c: d for c, d in b.items() if c != "S"} for a, b in M.items()}, word=w, fragile=ch)
        json.dump(R, open(os.path.join(HERE, "swj1_read.json"), "w"), indent=1)
    P(f"{time.time() - t0:.0f} s"); P("SWJ1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."); open(os.path.join(HERE, f"swj1_{m}.out"), "w").write("\n".join(OUT) + "\n")

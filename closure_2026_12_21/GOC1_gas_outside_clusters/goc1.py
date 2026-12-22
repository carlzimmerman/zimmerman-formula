#!/usr/bin/env python3
"""GOC1 parts 1 and 2 (FROZEN_CRITERIA.md 1b57d9dba0). Gas outside light clusters, weighed by the pressure its weight causes.
    python3 goc1.py checks  -> goc1_checks.out (map geometry, identity, mocks, empty sky; no cluster is read)
    python3 goc1.py         -> goc1.out, goc1.json      (cache/ from goc1_extract.py first; about 40 s, 6 workers)
kappa = 1/2, 5.41 and L* FITTED; no a0 anywhere, so both footings read the same; adopts nothing."""
from goc1_lib import *; from multiprocessing import Pool; import json, time
C = catalogue(); OUT = []; FULL = .92; T0 = time.time()
def P(s=""): print(s, flush=True); OUT.append(s)
def load(kind): f = np.load(os.path.join(HERE, "cache", f"y_{kind}.npz")); return f["i"], f["y"], f["rms"]
def stack(kind, lab, cut=None, eq=False, lohi=None, z=(.04, .35), base=None):
    i, y, rms = load(kind) if base is None else base; lo, hi = lohi or BINS[lab]; m = (C["M5"][i] > lo) & (C["M5"][i] <= hi) & (C["z"][i] > z[0]) & (C["z"][i] < z[1])
    if cut is not None: m &= cut(i, y, rms)
    i, y, rms = i[m], y[m], rms[m]; A = C["A"][i]; return Stack(C, i, y / A[:, None], np.ones(len(i)) if eq else (A * C["th"][i] / rms) ** 2)
def summary(o): q, b = o["q"], o["b"]; e = b.std(0); D = q[1] - q[0]; eD = (b[:, 1] - b[:, 0]).std(); return dict(s_in=q[0], e_in=e[0], s_out=q[1], e_out=e[1], s_far=q[2], e_far=e[2], neigh=q[3], e_neigh=e[3], D=D, eD=eD, sig=D / eD, x2=o["x2"], dof=o["dof"], N=o["N"], M=o["M"] / 1e14, z=o["z"], th=o["th"], c5=o["c5"], fx=o["fx"] / CB, neff=o["neff"])
def word(s, turb=None):
    e = math.hypot(s["e_out"], .24 * s["s_out"]); t = turb or s; et = math.hypot(t["e_out"], .24 * t["s_out"])
    if s["sig"] >= 3: return "FOUND OUTSIDE" if s["s_out"] + 2 * e >= FULL else "SOME FOUND"
    return "MISSING THERE TOO" if s["sig"] < 2 and t["s_out"] + 3 * et <= FULL else "UNDECIDED"
def line(n, s): return f"  {n:34s} N {s['N']:5d}  s_in {s['s_in']:.3f} +- {s['e_in']:.3f}   s_out {s['s_out']:+.3f} +- {s['e_out']:.3f}   s_far {s['s_far']:+.2f} +- {s['e_far']:.2f}   out - in {s['D']:+.3f} ({s['sig']:+.1f} sigma)   chi2 {s['x2']:.1f}/{s['dof']}"
b2p = lambda a, z: a * 1e-6 / (6.6524587e-25 / 510998.95 * 3.0856776e24) * (1 + z) * 1e3                      # neighbours: bias times <b P_e>, meV cm^-3
# ---------------------------------------------------------------- mocks on empty-sky noise
TRUTH = {"0.6 everywhere": lambda x: .6 + 0 * x, "0.6 inside, 1.17 outside": lambda x: np.where(x < 1, .6, 1.17), "0.37 inside, 1.0 outside": lambda x: np.where(x < 1, .37, 1.0)}
def mock(a):
    lab, tr, seed = a; i, y, rms = load("random"); m = (C["M5"][i] > BINS[lab][0]) & (C["M5"][i] <= BINS[lab][1]) & (C["z"][i] > .04); i, y, rms = i[m], y[m], rms[m]; rng = np.random.default_rng(seed); n = len(i); A = C["A"][i]; k = rng.permutation(n)
    c5 = c500(float(np.average(C["M5"][i], weights=(A * C["th"][i] / rms) ** 2)), .15); sig = np.array([b @ project(weight(TRUTH[tr], c5)) for b in BG]); sg = SB / C["th"][i]; L = C["R5"][i] * (1 + C["z"][i])
    W = np.array([np.interp(sg, SG, sig[:, j]) for j in range(NB)]).T * np.exp(rng.normal(0, .3, n) - .045)[:, None]; H = np.array([np.interp(L, LG, TW[2.4][:, j]) for j in range(NB)]).T * (2.4e-9 * (1.6 if lab == "heavy" else 1) / A)[:, None]
    r = y / rms[:, None]; r = r - r.mean(0); r = r[k] * rng.choice([-1., 1.], n)[:, None]                 # each mock gets its own noise: places shuffled, signs flipped at random
    o = fit(Stack(C, i, r * rms[:, None] / A[:, None] + W + H, (A * C["th"][i] / rms) ** 2), n=200, seed=seed, c5=c5); return tr, lab, o["q"], o["b"].std(0)
def checks(pool):
    from astropy.wcs import WCS
    hd = fits.Header.fromstring(open(os.path.join(ACT, "header_ComptonY.fits"), "rb").read(2880).decode("ascii")); tp = np.array([[12.3, -55.0], [133.7, 1.2], [200.1, -30.5], [355.2, -40.9], [179.99, -10.0]]); px = WCS(hd).all_world2pix(tp, 0); g = max(max(abs(col(a) - p[0]), abs(row(b) - p[1])) for (a, b), p in zip(tp, px)); P(f"KA1 map geometry against the header: {g:.0e} pixel: {'PASS' if g < .01 else 'FAIL'}")
    p = weight(lambda x: np.where(x < 1, .6, 1.17), 3.0); r = [gas_from_pressure(p, a, b, 3.0) / (CB * (nfwm(b, 3.0) - nfwm(a, 3.0))) for a, b in ((.3, .98), (1.02, 2))]; P(f"Identity: gas read back from its own pressure {r[0]:.3f} and {r[1]:.3f} for planted 0.600 and 1.170: {'PASS' if abs(r[0] - .6) < .01 and abs(r[1] - 1.17) < .02 else 'FAIL'}")
    R = pool.map(mock, [("light", t, s) for t in TRUTH for s in range(96)] + [("heavy", "0.6 inside, 1.17 outside", s) for s in range(96)], chunksize=2); ok = True
    for t, lab in [(t, "light") for t in TRUTH] + [("0.6 inside, 1.17 outside", "heavy")]:
        q = np.array([r[2] for r in R if r[0] == t and r[1] == lab]); e = np.array([r[3] for r in R if r[0] == t and r[1] == lab]); a, b = {"0.6 everywhere": (.6, .6), "0.6 inside, 1.17 outside": (.6, 1.17), "0.37 inside, 1.0 outside": (.37, 1.0)}[t]; m = np.median(q, 0); g = abs(m[0] - a) < .05 and abs(m[1] - b) < .05; ok &= g
        P(f"KA2 mocks, {lab}, planted {t}: s_in {m[0]:.3f} (scatter {q[:, 0].std():.3f}, quoted {np.median(e[:, 0]):.3f}), s_out {m[1]:.3f} (scatter {q[:, 1].std():.3f}, quoted {np.median(e[:, 1]):.3f}), s_far {m[2]:.2f}: {'PASS' if g else 'FAIL'}")
    P("Empty sky, the same clusters at random places (shares must be 0 within 3 sigma):"); ok2 = True
    for lab in BINS: s = summary(fit(stack("random", lab))); g = abs(s["s_in"]) < 3 * s["e_in"] and abs(s["s_out"]) < 3 * s["e_out"]; ok2 &= g; P(line(lab, s) + f"  {'PASS' if g else 'FAIL'}")
    s = summary(fit(stack("moved", "light"))); P(line("light, moved by 1 to 3 degrees", s)); return ok, ok2
# ---------------------------------------------------------------- the real stacks
def notwild(i, y, rms):
    A, th = C["A"][i], C["th"][i]; w = (A * th / rms) ** 2; T = y / A[:, None]; mu = (w[:, None] * T).sum(0) / w.sum(); r = (y - A[:, None] * mu) * (th / rms)[:, None]; r -= np.median(r, 0); return (np.abs(r) < 5 * 1.4826 * np.median(np.abs(r), 0)).all(1)
SW = {"dust-deprojected map": dict(kind="dust"), "neighbours all the way in": dict(rx=0.0), "last shell 2-6": dict(shells="last 2-6"), "equal weights": dict(eq=True), "other clusters masked": dict(kind="masked"), "concentration x 0.7": dict(cf=.7), "concentration x 1.4": dict(cf=1.4), "true mass 0.75 of catalogue": dict(m=.75), "true mass 1.1 of catalogue": dict(m=1.1), "turbulence bracket": dict(turb=True), "shells split at 1.5, 2.25": dict(shells="split 1.5, 2.25"), "more than 50 counts": dict(cut="cts"), "purity: PCONT < 0.02": dict(cut="pc"), "5 sigma outliers removed": dict(cut="wild")}
PR = {"z below 0.12": dict(z=(.04, .12)), "z above 0.12": dict(z=(.12, .35)), "lower mass half": dict(half=0), "upper mass half": dict(half=1)}
CUT = {"cts": lambda i, y, r: C["cts"][i] > 50, "pc": lambda i, y, r: C["pc"][i] < .02, "wild": notwild, None: None}; HALF = {"light": 1e14, "middle": 2e14, "heavy": 4.5e14}
def job(a):
    lab, n, kw = a; kw = dict(kw); kind = kw.pop("kind", "real"); cut = CUT[kw.pop("cut", None)]; eq = kw.pop("eq", False); z = kw.pop("z", (.04, .35)); cf = kw.pop("cf", 1.0); h = kw.pop("half", None); lo, hi = BINS[lab]; lohi = None if h is None else ((lo, HALF[lab]) if h == 0 else (HALF[lab], hi)); S = stack(kind, lab, cut, eq, lohi, z); o = fit(S, c5=c500(S.M, S.z) * cf, **kw); return lab, n, summary(o), o["b"], o["fxb"], (o["d"], o["e"], o["X"], o["a"])
def budget(lab, s, c5):
    m2, m4 = nfwm(2.0, c5), nfwm(4.0, c5); i = s["s_in"] * (1 + FSTAR[lab]); st = .012 / CB; b2 = (i + (s["s_out"] + st) * (m2 - 1)) / m2; b4 = (i + (s["s_out"] + st) * (m2 - 1) + (s["s_far"] + st) * (m4 - m2)) / m4; return i, b2, b4
def main(pool):
    P("GOC1 parts 1 and 2: the gas just outside clusters, weighed by the pressure it causes. kappa = 1/2, 5.41 and L* FITTED; no a0; adopts nothing\n"); J = [(lab, n, k) for lab in BINS for n, k in [("primary", {})] + list(SW.items()) + list(PR.items())]; R = {(l, n): (s, b, f, x) for l, n, s, b, f, x in pool.map(job, J, chunksize=1)}; RES = {}
    P("PRIMARY (gas shares in units of the cosmic baryon share; thermal pressure only, so a floor)")
    for lab in BINS: s = R[lab, "primary"][0]; P(line(lab, s)); P(f"      weighted mean M500 {s['M']:.2f}e14, z {s['z']:.3f}, theta500 {s['th']:.1f} arcmin, c500 {s['c5']:.2f}, effective number {s['neff']:.0f}; X-ray gas inside R500 {s['fx']:.3f}; neighbours b<bP> {b2p(s['neigh'], s['z']):.2f} +- {b2p(s['e_neigh'], s['z']):.2f} meV/cm3")
    P("\n  measured scaled pressure per annulus, light bin (value, error, model):"); d, e, X, a = R["light", "primary"][3]; m = a @ X; k = a[-1]
    for j in range(NB): P(f"    x {XE[j]:.2f}-{XE[j + 1]:.2f}: {d[j] - k:+.5f} +- {e[j]:.5f}   model {m[j] - k:+.5f}   of which neighbours {a[-2] * X[-2][j]:+.5f}")
    P("\nWORDS (light bin graded; the others printed)"); W = {}
    for lab in BINS:
        t = R[lab, "turbulence bracket"][0]; w0 = word(R[lab, "primary"][0], t); ch = [n for n in SW if word(R[lab, n][0], t) != w0]; W[lab] = w0 + (" [FRAGILE]" if ch else ""); P(f"  {lab:7s} {W[lab]}" + (f"   changed by: " + "; ".join(f"{n} ({word(R[lab, n][0], t)})" for n in ch) if ch else ""))
    for lab in BINS:
        P(f"\n{lab.upper()} BIN, sweeps")
        for n in list(SW) + list(PR): P(line(n, R[lab, n][0]))
    P("\nTWO-SIDED CHECK on rule 5 as written: baryons (gas + stars) over the full share, inside 1, 2, 4 R500")
    for lab in BINS:
        for n in ("primary", "turbulence bracket", "true mass 0.75 of catalogue"):
            s, b, _, _ = R[lab, n]; v = budget(lab, s, s["c5"]); bb = np.array([budget(lab, dict(s_in=q[0], s_out=q[1], s_far=q[2]), s["c5"]) for q in b]).std(0); e = [math.hypot(x, .24 * y) for x, y in zip(bb, v)]; RES[f"budget|{lab}|{n}"] = [v, e]; P(f"  {lab:7s} {n:28s} " + "   ".join(f"{y:.2f} +- {x:.2f} (+- {q:.2f} with the mass scale)" for y, x, q in zip(v, bb, e)) + ("   TOO MANY BARYONS" if any(y - 3 * q > 1 for y, q in zip(v[1:], e[1:])) else ""))
    P("\nPART 2. Pressure-weighed gas over X-ray gas inside R500, light over heavy (1 = X-ray gas right; 1.38 = 0.14 dex too low in light clusters)"); QW = {}
    for n in ["primary"] + list(SW):
        (sl, bl, fl, _), (sh, bh, fh, _) = R["light", n], R["heavy", n]; r = lambda s, f: s / f; ql, qh = sl["s_in"] / sl["fx"], sh["s_in"] / sh["fx"]; Q = ql / qh; e = math.hypot(Q * math.hypot((bl[:, 0] / (fl / CB)).std() / ql, (bh[:, 0] / (fh / CB)).std() / qh), .115 * Q)
        QW[n] = (Q, e, "X-RAY GAS SOUND" if Q + 2 * e <= 1.38 and abs(Q - 1) <= 2 * e else "X-RAY GAS LOW" if Q - 2 * e >= 1 and abs(Q - 1.38) <= 2 * e else "NO POWER"); P(f"  {n:30s} light {ql:.2f}  middle {R['middle', n][0]['s_in'] / R['middle', n][0]['fx']:.2f}  heavy {qh:.2f}   Q {Q:.2f} +- {e:.2f}   {QW[n][2]}")
    w2 = QW["primary"][2] + (" [FRAGILE]" if any(v[2] != QW["primary"][2] for v in QW.values()) else ""); P(f"  word: {w2}")
    h = R["heavy", "primary"][0]; t = .547 / (nfwm(1.5, h["c5"]) - 1); r = h["s_out"] / h["s_in"]; P(f"\nKA3 heavy bin s_out/s_in {r:.2f} against X-COP's {t:.2f}: {'PASS' if abs(r - t) <= .30 else 'FAIL'}")
    i, y, rms = load("real"); k = a[-1]; S = stack("real", "light"); S.T = S.T.copy(); S.T[:, 4:] = k + .5 * (S.T[:, 4:] - k); s = summary(fit(S)); P(f"MUTATE pressure beyond R500 halved: {word(s)}  (s_out {s['s_out']:+.2f}, out - in {s['sig']:+.1f} sigma): {'BITES' if word(s) != word(R['light', 'primary'][0]) else 'DOES NOT BITE'}")
    s = summary(fit(stack("moved", "light"))); P(f"MUTATE clusters moved by 1 to 3 degrees: s_in {s['s_in']:+.3f} +- {s['e_in']:.3f}: {'BITES' if abs(s['s_in']) < 3 * s['e_in'] else 'DOES NOT BITE'}")
    RES.update(words=W, part2={k: v for k, v in QW.items()}, word2=w2, fits={f"{l}|{n}": v[0] for (l, n), v in R.items()}, profile={l: [list(map(float, R[l, "primary"][3][0])), list(map(float, R[l, "primary"][3][1]))] for l in BINS}); json.dump(RES, open(os.path.join(HERE, "goc1.json"), "w"), indent=1, default=float); P(f"\n{time.time() - T0:.0f} s")
if __name__ == "__main__":
    chk = sys.argv[1:] == ["checks"]
    with Pool(6) as pool: checks(pool) if chk else main(pool)
    open(os.path.join(HERE, "goc1_checks.out" if chk else "goc1.out"), "w").write("\n".join(OUT) + "\n")

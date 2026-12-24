"""RGO1: at equal ordinary pull, do rings further out turn slower than the law, in every kind of disc? Rules saved first; discs never read for this; every plain cause we could name given its own row.
miss = own level of each disc + one free curve in ordinary pull + mass term + d x log10(ring over disc length)
python3 -W ignore -B rgo1.py plan seed M | rules | run [out file]      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, glob, subprocess; sys.dont_write_bytecode = True
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_12_22", "GSH1_gas_share_of_equal_discs"))
import numpy as np, gsh1 as A
from scipy.interpolate import BSpline
P_, L10, A0 = A.P, np.log10, A.P.A0; LN = math.log(10); STORE = os.path.join(A.B.REPO, "_external_data", "rgo1_rings.npz"); OUT = []
SM, SG, SZ = np.array([.10, .15, .15]), np.array([.05, .05, .05]), np.array([.04, .08, .08])      # listed errors by source (SPARC, Apertif, WALLABY), dex: star mass, gas mass, star size
WIG, SLO = .014, .068                          # own wiggle and own slope with pull of a disc: EQP1's two numbers, from the old discs, kept
LO, HI, STEP, K = -2., .6, .2, 14; KN = np.r_[[-2.] * 4, -1.35, -1., -.6, -.1, [.6] * 4]; NF = len(KN) - 4
PLANT = dict(canonical=-.161, alt=-.165)       # EQP1's after-the-word numbers: what has to repeat
LAWS, HALOS = ("LAW", "FULL", "NEIGHBOURS", "CURVE"), ("MOSTER", "BEHROOZI"); TR = LAWS + HALOS + ("PLANT",)
def P(s=""): print(s, flush=True); OUT.append(s)
def get(): D = dict(np.load(STORE)); D["id"] = D["id"].astype(int); D["src"] = D["src"].astype(int); return D
def sub(D, k):
    """only the discs in k"""
    n = np.cumsum(k) - 1; i = D["id"]; q = k[i]; return {a: (n[i[q]] if a == "id" else v[q] if len(v) == len(i) else v[k]) for a, v in D.items()}
def image(D): D = sub(D, np.isfinite(D["Rdi"]) & (D["inc"] >= 30) & (D["inter"] == 0)); return dict(D, st=D["sti"], Rd=D["Rdi"])
expo = lambda r, Rd: P_.exp_v2(r, 1., Rd)
def table(D, a0, foot, rmin=1., beams=1., drop=False, shift=False, grad=0., gas=0., stars=0.):
    """means per disc and per step of 0.2 dex in ordinary pull"""
    i, r, N = D["id"], D["r"], len(D["ms"]); u = np.log10(r / D["Rd"][i]); st = D["st"] * 10 ** (stars + grad * u); gs = D["gs"] * 10 ** gas; b = np.maximum(st + gs, 1.); p = L10(b / r / a0); law = lambda b, r: L10(P_.law(b, r, a0)); base = law(b, r); h = .05
    y = L10(np.maximum(D["V"], 1.)) - base - (D["shc" if foot == "canonical" else "sha"] if shift else 0.); f = lambda s, g: (law(np.maximum(s + g, 1.), r) - base) / h; S, H, T = f(st * 10 ** h, gs), f(st, gs * 10 ** h), (law(b * 10 ** h, r * 10 ** h) - base) / h; Z_ = f(st * expo(r, D["Rd"][i] * 10 ** h) / expo(r, D["Rd"][i]), gs)
    ms, mg = D["ms"] + stars, D["mg"] + gas; m = L10(10 ** ms + 10 ** mg); x = mg - ms - A.mid(np.clip(m, 8.5, 11.5)); ok = (r >= rmin * D["Rd"][i]) & (r >= .98 * beams * D["beam"][i]) & (p > LO) & (p < HI) & (b > 1) & (D["V"] > 0)
    if drop: ok &= r < D["last"][i] * .999
    e = np.minimum(D["eV"], .15 * D["V"]) / D["V"] / LN; key = i[ok] * 100 + np.floor((p[ok] - LO) / STEP).astype(int); q, inv = np.unique(key, return_inverse=True); cnt = np.bincount(inv).astype(float); d = q // 100; pos = np.arange(len(q)) - np.searchsorted(d, d); mk = np.zeros((N, K), bool); mk[d, pos] = True; good = mk.sum(1) >= 2; Z = {}
    for n, a in dict(y=y, p=p, w=u, S=S, H=H, T=T, R=Z_, e2=e * e).items(): z = np.zeros((N, K)); z[d, pos] = np.bincount(inv, a[ok]) / cnt / (cnt if n == "e2" else 1); Z[n] = z[good]
    Z.update(mk=mk[good], x=x[good], m=m[good], src=D["src"][good], eD=D["eD"][good]); return Z
def invcov(Z):
    mk, k = Z["mk"], Z["src"]; o = lambda a, s: (a * mk)[:, :, None] * (a * mk)[:, None, :] * np.broadcast_to(s, (len(k),))[:, None, None] ** 2; q = Z["p"] - ((Z["p"] * mk).sum(1) / mk.sum(1))[:, None]; j = np.arange(K)
    V = o(np.ones(mk.shape), .5) + o(Z["S"], SM[k]) + o(Z["H"], SG[k]) + o(Z["T"], Z["eD"] / LN) + o(Z["R"], SZ[k]) + o(q, SLO); V[:, j, j] += np.where(mk, Z["e2"] + WIG ** 2, 1.); return np.linalg.inv(V)
def design(Z, share=False):
    p, mk = Z["p"], Z["mk"]; B = BSpline.design_matrix(np.clip(p, LO + 1e-6, HI - 1e-6).ravel(), KN, 3).toarray().reshape(*p.shape, NF); C = [Z["w"]] + ([Z["x"][:, None] * Z["w"]] if share else []) + [(Z["m"][:, None] - 10.3) * -p] + [B[..., k] for k in range(1, NF)]; return np.stack(C, -1) * mk[..., None]
def loose(q):
    """a very loose prior, 0.5 dex, on the numbers of the free curve: only matters where a small set has no rings"""
    return np.diag(np.r_[np.zeros(q - NF + 1), np.full(NF - 1, 4.)])
def fit(Z, share=False, Vi=None):
    """a disc far beyond chance counts less"""
    X = design(Z, share); Vi = invcov(Z) if Vi is None else Vi; y = Z["y"] * Z["mk"]; XV = np.einsum("nkq,nkl->nql", X, Vi); Ai, bi = XV @ X, np.einsum("nql,nl->nq", XV, y); n = Z["mk"].sum(1) - 1.; top = n + 2 * np.sqrt(2 * n); w = np.ones(len(n))
    pr = loose(X.shape[-1])
    for _ in range(4): b = np.linalg.solve(np.tensordot(w, Ai, 1) + pr, w @ bi); r = y - np.einsum("nkq,q->nk", X, b); c = np.einsum("nk,nkl,nl->n", r, Vi, r); w = np.minimum(1, top / np.maximum(c, 1e-9))
    return b, Ai, bi, w
def redraw(f, n=400, idx=(0,), seed=9):
    b, Ai, bi, w = f; rng = np.random.default_rng(seed); N = len(w); o = []
    for _ in range(n): c = np.bincount(rng.integers(0, N, N), minlength=N) * w; o.append(np.linalg.solve(np.tensordot(c, Ai, 1) + loose(len(b)), c @ bi)[list(idx)])
    return np.array(o).std(0)
def neigh(b, r, a0, e):
    """the law beside a steady pull of the neighbours, e in a0 (one-dimensional form of Famaey and McGaugh 2012 for the simple curve)"""
    x = b / r / a0; a, c = e * (1 + e / 2) / (1 + e), 1 + e; h = .5 - a / x; return np.sqrt(b * np.maximum(h + np.sqrt(h * h + c / x), 1e-3))
def fake(D, truth, rng, a0, foot):
    """speeds under one truth, then every error we know: star and gas mass, distance, star size, star weight drifting outward (0.05 dex per factor ten), tilt, a slow warp (0.03 dex by the last ring), blurred inner rings (fresh discs), own wiggle and slope, ring speed errors. The masses, sizes and distances handed on are the wrong ones"""
    N = len(D["ms"]); i, k, r = D["id"], D["src"], D["r"]; n = lambda: rng.normal(size=N); b = np.maximum(D["st"] + D["gs"], 1.); p = L10(b / r / a0); u = L10(r / D["Rd"][i]); base = L10(P_.law(b, r, a0))
    if truth in HALOS: v = A.D.fore(dict(r=r, Ms=10 ** D["ms"][i], Mg=10 ** D["mg"][i], st=np.maximum(D["st"], 1.), gs=D["gs"]), truth.lower(), a0, dm=(.2 * n())[i], dc=(.11 * n())[i])
    elif truth == "FULL": v = base + D["shc" if foot == "canonical" else "sha"]
    elif truth == "NEIGHBOURS": v = L10(neigh(b, r, a0, (.05 * 10 ** (.3 * n()))[i]))
    elif truth == "CURVE": v = base + rng.uniform(-.3, .3) * np.clip(-1. - p, 0, None) + rng.uniform(-.1, .1) * p
    else: v = base + (PLANT[foot] * u if truth == "PLANT" else 0.)
    step = np.clip(np.floor((p - LO) / STEP).astype(int), 0, 60); t = np.clip((r / D["last"][i] - .25) / .75, 0, 1); im = np.clip(D["inc"] + D["ei"] * n(), 15, 88); v = v + rng.normal(size=(N, 61))[i, step] * WIG + (n() * SLO)[i] * (p + .8) + L10(np.sin(np.radians(D["inc"])) / np.sin(np.radians(im)))[i] + (.03 * n())[i] * t
    blur = np.abs(.15 * n())[i] * np.exp(-r / np.maximum(D["beam"][i], 1e-3)); v = 10 ** v * (1 - np.minimum(blur, .6)); v = np.maximum(v + rng.normal(size=len(v)) * np.minimum(D["eV"], .15 * v), 5.)
    s, g, d, z, w = n() * SM[k], n() * SG[k], L10(np.clip(1 + D["eD"] * n(), .5, 2)), n() * SZ[k], .05 * n(); shape = expo(r, (D["Rd"] * 10 ** z)[i]) / expo(r, D["Rd"][i]) * 10 ** (w[i] * u)
    return dict(D, V=v, st=D["st"] * 10 ** (s + d)[i] * shape, gs=D["gs"] * 10 ** (g + d)[i], ms=D["ms"] + s + 2 * d, mg=D["mg"] + g + 2 * d, r=r * 10 ** d[i], Rd=D["Rd"] * 10 ** (d + z), last=D["last"] * 10 ** d, beam=D["beam"] * 10 ** d)
def sets(D):
    """who counts. MAIN new: tilt 30 and more, not interacting"""
    inc, s, m, new, calm = D["inc"], D["src"], L10(10 ** D["ms"] + 10 ** D["mg"]), D["new"] == 1, D["inter"] == 0; ok = (inc >= 30) & calm
    return {"NEW": new & ok, "NEW, SPARC alone": new & ok & (s == 0), "NEW, Apertif and WALLABY": new & ok & (s > 0), "NEW, tilt 20 to 30 and interacting too": new, "NEW, tilt 40 to 80": new & ok & (inc >= 40) & (inc <= 80), "NEW, above 10^9": new & ok & (m >= 9), "OLD": ok & ~new, "ALL": ok, "ALL, SPARC alone": ok & (s == 0), "ALL, Apertif and WALLABY": ok & (s > 0), "ALL, tilt 45 to 75": ok & (inc >= 45) & (inc <= 75), "ALL, above 10^9.5": ok & (m >= 9.5)}
WAYS = {"rings within 1.5 beams out": dict(beams=1.5), "beyond two disc lengths": dict(rmin=2.), "last ring out": dict(drop=True), "full field equation": dict(shift=True), "stars lighter outward, 0.1 dex per factor ten": dict(grad=-.1), "gas 0.15 dex heavier": dict(gas=.15), "stars 0.15 dex heavier": dict(stars=.15)}
IMG = "ALL, star discs from images"; OTHER = ("full field equation", "stars lighter outward, 0.1 dex per factor ten", "gas 0.15 dex heavier", "stars 0.15 dex heavier")      # these ask "what if this is the true weighing or the true law": judged by the lines of ALL
def rows(D):
    """name -> (discs, way of reading)"""
    s = sets(D); o = {q: (k, {}) for q, k in s.items()}; o["NEW, rings within 1.5 beams out"] = (s["NEW"], dict(beams=1.5)); o.update({"ALL, " + q: (s["ALL"], kw) for q, kw in WAYS.items()}); return o
SUSPECTS = ["ALL, " + q for q in WAYS] + [IMG, "ALL, SPARC alone", "ALL, Apertif and WALLABY", "ALL, tilt 45 to 75", "ALL, above 10^9.5"]; NEWROWS = ["NEW, SPARC alone", "NEW, Apertif and WALLABY", "NEW, tilt 20 to 30 and interacting too", "NEW, tilt 40 to 80", "NEW, above 10^9", "NEW, rings within 1.5 beams out"]
def take(Z, k): return {q: v[k] for q, v in Z.items()}
def plan(seed, M):
    D = get(); rng = np.random.default_rng(seed); R = {}; rw = {q: v for q, v in rows(D).items() if q[5:] not in OTHER}; I = image(D)
    for t in TR:
        for foot in A0:
            for _ in range(M):
                a0 = A0[foot]; F = fake(D, t, rng, a0, foot)
                for q, (k, kw) in rw.items():
                    if foot == "alt" and q not in ("NEW", "OLD", "ALL"): continue
                    R.setdefault(f"{t}|{foot}|{q}", []).append(float(fit(table(sub(F, k), a0, foot, **kw))[0][0]))
                if foot == "canonical": R.setdefault(f"{t}|{foot}|{IMG}", []).append(float(fit(table(fake(I, t, rng, a0, foot), a0, foot))[0][0]))
    json.dump(R, open(os.path.join(HERE, f"rgo1_plan_{seed}.json"), "w"))
def pooled():
    R = {}
    for f in sorted(glob.glob(os.path.join(HERE, "rgo1_plan_*.json"))):
        for t, v in json.load(open(f)).items(): R.setdefault(t, []).extend(v)
    return {t: np.array(v) for t, v in R.items()}
def lines(R, foot, q):
    """law: below this fewer than 1 sky in 100 of the kindest law truth; plant: above this fewer than 1 in 40 of skies with EQP1's slope; halos: 95 per cent range of the two recipes"""
    q = "ALL" if q[5:] in OTHER else q; f = foot if f"LAW|{foot}|{q}" in R else "canonical"; g = lambda t: (R[f"{t}|{f}|{q}"].mean(), R[f"{t}|{f}|{q}"].std()); h = [g(t) for t in HALOS]; law = min(m - 2.33 * s for m, s in map(g, LAWS)); return dict(law=law, power=float(np.mean(R[f"PLANT|{f}|{q}"] <= law)), plant=(lambda m, s: m + 1.96 * s)(*g("PLANT")), hlo=min(m - 1.96 * s for m, s in h), hhi=max(m + 1.96 * s for m, s in h))
def repeat(d, l): a, b = d <= l["law"], d <= l["plant"]; return "REPEATS" if a and b else "REPEATS, WEAKER" if a else "CANNOT TELL" if b else "DOES NOT REPEAT"
def halo(d, l): return "STEEPER THAN HALOS MAKE IT" if d < l["hlo"] else "LESS THAN HALOS MAKE IT" if d > l["hhi"] else "AS HALOS MAKE IT"
def lane(rep, gone, soft):
    if any(r == "DOES NOT REPEAT" for r in rep) or max(gone) >= 3: return "NOT SHOWN"
    if any(r == "CANNOT TELL" for r in rep): return "CANNOT TELL"
    return "HOLDS, FRAGILE" if max(gone) or soft else "HOLDS"
def rules():
    R, D = pooled(), get(); rw = rows(D); P("made-up skies per truth and footing: %d; discs in each row are counted with two or more steps of pull" % len(R["LAW|canonical|NEW"]))
    for foot in A0:
        for q in list(rw) + [IMG]:
            if (foot == "alt" and q not in ("NEW", "OLD", "ALL")) or q[5:] in OTHER: continue
            l = lines(R, foot, q); Z = table(sub(D, rw[q][0]), A0[foot], foot, **rw[q][1]) if q != IMG else table(image(D), A0[foot], foot); P(f"{foot}, {q} ({len(Z['x'])} discs): law line {l['law']:+.3f}, EQP1's slope would pass it in {l['power']:.0%}{'' if l['power'] >= .8 else ' (too weak: no vote)'}, EQP1's slope up to {l['plant']:+.3f}, halos {l['hlo']:+.3f} to {l['hhi']:+.3f}"); g = lambda t: R[f"{t}|{foot}|{q}"]; P("     " + ", ".join(f"{t} {g(t).mean():+.3f} +- {g(t).std():.3f}" for t in TR))
            if q == "NEW": P("     words told: " + "; ".join(f"{t}: " + ", ".join(f"{w} {np.mean([repeat(d, l) == w for d in g(t)]):.0%}" for w in ("REPEATS", "REPEATS, WEAKER", "CANNOT TELL", "DOES NOT REPEAT") if any(repeat(d, l) == w for d in g(t))) for t in TR))
def run():
    q_ = lambda *a: subprocess.run(["git", *a], cwd=HERE, capture_output=True, text=True); st = q_("status", "--porcelain", "--", "FROZEN_CRITERIA.md", "rgo1.py", "rgo1_store.py", "rgo1_rules.out")
    if st.returncode or st.stdout.strip() or not q_("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md").stdout.strip(): sys.exit("rules or program not committed: nothing is read")
    D, R = get(), pooled(); rw = rows(D); J = {}
    for foot in A0:
        a0 = A0[foot]; J[foot] = {}; P(f"== {foot}: log speed per factor ten further out, at equal ordinary pull")
        for q in ["NEW"] + NEWROWS + ["OLD", "ALL"] + SUSPECTS:
            Z = table(sub(D, rw[q][0]), a0, foot, **rw[q][1]) if q != IMG else table(image(D), a0, foot); f = fit(Z); d, e, l = float(f[0][0]), float(redraw(f)[0]), lines(R, foot, q); J[foot][q] = dict(d=d, e=e, n=len(Z["x"]), **l); w = repeat(d, l) if q == "NEW" else halo(d, l) if q == "ALL" else ("stays below" if d <= l["law"] else "NOT below") + " the law line" + ("" if l["power"] >= .8 or q == "OLD" else " (too weak, no vote)"); J[foot][q]["word"] = w
            P(f"   {q:62s} {len(Z['x']):3d} discs {d:+.3f} +- {e:.3f}; law line {l['law']:+.3f} -> {w}")
            if q in ("NEW", "ALL"): f = fit(Z, True); e = redraw(f, idx=(0, 1)); J[foot][q]["gas"] = [float(v) for v in (*f[0][:2], *e)]; P(f"        with gas share beside it: outward {f[0][0]:+.3f} +- {e[0]:.3f}, gas share x outward {f[0][1]:+.3f} +- {e[1]:.3f}")
    rep = [J[f]["NEW"]["word"] for f in A0]; bad = lambda f, Q: [q for q in Q if J[f][q]["word"] == "NOT below the law line"]; gone, soft = [bad(f, SUSPECTS) for f in A0], [bad(f, NEWROWS) for f in A0]; w = lane(rep, [len(g) for g in gone], any(len(s) >= 2 for s in soft))
    for f in A0: a, b = J[f]["NEW"], J[f]["OLD"]; P(f"{f}: new less old discs {a['d'] - b['d']:+.3f} +- {math.hypot(a['e'], b['e']):.3f}")
    P(f"never-read discs: {' / '.join(rep)}; suspects that take it away: {gone[0]} / {gone[1]}; new rows above their law line: {soft[0]} / {soft[1]}; size: {' / '.join(J[f]['ALL']['word'] for f in A0)}"); P(f"LANE WORD: {w}"); J["word"] = w; json.dump(J, open(os.path.join(HERE, "rgo1.json"), "w"), indent=1)
END = "RGO1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "plan": plan(int(a[1]), int(a[2]))
    if a[0] in ("rules", "run"): {"rules": rules, "run": run}[a[0]](); P(END); open(os.path.join(HERE, "rgo1_rules.out" if a[0] == "rules" else "rgo1.out"), "w").write("\n".join(OUT) + "\n")

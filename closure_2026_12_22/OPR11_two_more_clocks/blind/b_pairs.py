"""OPR11 blind, step 3: lone pairs under the threshold clock. Own mover (b_move.c), own width estimate. Data taken: the simulated true pairs, WGH1's stored ratios D (DESI over simulation) and its score formula, KWH1's convention for the held share.
What is left of the push at distance d is the two-body curve of b_twobody at d/(R1 + R2); R = outermost radius where the flux of a simulated halo's cold mass is D0. python3 b_pairs.py"""
import os, sys, json, math, ctypes; sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np; from scipy.special import erf; from scipy.optimize import minimize; from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); EXT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(HERE))), "_external_data"); LG = []; BAD = 0
def P(s=""): print(s, flush=True); LG.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
G = 4.30091727e-6; KPC = 3.0856775814913673e19; A0 = {f: a * KPC / 1e6 for f, a in (("canonical", 9.3603e-11), ("alt", 1.1312e-10))}; FT = tuple(A0); YV = (.05, .08, .10, .13, .16, .185); LAM = .7 * .07 ** 2; AL = ((.876, .127), (.852, .112))
Z = np.load(os.path.join(EXT, "ktp1", "sc", "truepairs.npz")); Z = {k: Z[k].astype(float) for k in Z.files}; DAT = np.load(os.path.join(EXT, "wgh1", "score.npz")); D = DAT["D"]; DR = ("main", "z < 0.10", "third galaxy 0.6 dex", "|dv| < 1500", "DESI redshifts only")
nn = lambda x: np.log1p(x) - x / (1 + x); menc = lambda M, Rv, d: M * nn(np.minimum(d / Rv, 6) * 9) / nn(9)
SO = os.path.join(HERE, "b_move.so"); os.path.exists(SO) or os.system(f"cc -O3 -ffast-math -shared -fPIC -o '{SO}' '{HERE}/b_move.c' -lm"); lib = ctypes.CDLL(os.path.join(HERE, "b_move.so")); dp = ctypes.POINTER(ctypes.c_double); ptr = lambda a: a.ctypes.data_as(dp); DX = .005; XC = np.arange(0, 1.4 + DX / 2, DX)
def curve(kind):
    if kind == "step": return np.where(XC <= 1, 1., 0.)
    o = {float(k): v for k, v in json.load(open(f"{HERE}/b_twobody_point_0.025.json")).items()}
    if kind == "halo": h = {float(k): v for k, v in json.load(open(f"{HERE}/b_twobody_halo_0.025.json")).items()}; o = {k: max(v, h[k]) for k, v in o.items()}      # the stronger of the two
    x = np.array(sorted(k for k in o if k < 1.16)); y = np.array([o[k] for k in x]); return np.interp(XC, np.r_[0, x, 1.16], np.r_[1, y, 0])
def rule6(b, a0): R = 52.7 * (b / 1e10) ** (1 / 3); g = G * b / R ** 2; return (g / 2 + np.sqrt(g * g / 4 + g * a0)) / g - 1
RT = np.geomspace(5, 4000, 1500)
def rim(M, Rv, b, D0a): f = G * np.maximum(menc(M[:, None], Rv[:, None], RT) - b[:, None], 0) / RT ** 2 > D0a; k = f.shape[1] - 1 - f[:, ::-1].argmax(1); return np.where(f.any(1), RT[k], 1e-3)
LX = json.load(open(HERE + "/b_light.json"))["light"]
def xlight(l, f, y0, w): return np.array(LX[f][w][f"{y0:g}"])[np.clip(np.digitize(l, (10.7, 11.0, 11.2)), 0, 3)]
def move(f="canonical", y0=None, al=1., rs=1., held=0., ton=0., cur="point", back=False, rl=False, never=False, eps=5., eta=.02, sgn=1.):
    M1, M2, R1, R2 = Z["M1"] * al, Z["M2"] * al, Z["Rv1"] * al ** (1 / 3), Z["Rv2"] * al ** (1 / 3); b1, b2 = 1.3 * 10 ** Z["l1"], 1.3 * 10 ** Z["l2"]; r, v = np.ascontiguousarray(Z["r"].copy()), np.ascontiguousarray(Z["v"].copy()); on = never or y0 is not None; S = np.full(len(M1), -1.)
    if on and not never:
        D0a = y0 / (1 + y0) * A0[f]; S = rs * (rim(M1, R1, b1, D0a) + rim(M2, R2, b2, D0a))
        if rl: S = sum(np.sqrt(G * xlight(l, f, y0, "X") * xlight(l, f, y0, "N") * 10 ** l / D0a) for l in (Z["l1"], Z["l2"]))
    p = np.ascontiguousarray(np.c_[M1, M2, R1, R2, b1, b2, rule6(b1, A0[f]), rule6(b2, A0[f]), S]); c = sgn * curve(cur); go = lambda o, t0: lib.move(len(r), ptr(r), ptr(v), ptr(p), *map(ctypes.c_double, (3.8, t0, A0[f], held)), int(o), ptr(c), len(c), *map(ctypes.c_double, (DX, eps, LAM, eta, .004)))
    if never and sgn < 0: raise SystemExit
    if back: v *= -1; go(0, 0.); v *= -1
    go(on, ton); return r, v, S
RG = (50, 100, 200, 350, 500)
def widths(r, v, seed=11, nd=30, W=1000.):
    """speeds by ring at 10^11.3 Msun: most likely Gaussian plus a flat floor, both cut at W; nd fixed directions, the same for every run"""
    rng = np.random.default_rng(seed); V = 100 * ((10 ** Z["l1"] + 10 ** Z["l2"]) / 10 ** 11.3) ** (1 / 3); o = [[] for _ in range(4)]
    for _ in range(nd):
        u = rng.normal(size=r.shape); u /= np.linalg.norm(u, axis=1)[:, None]; n = rng.normal(0, 15, len(r)); z = (r * u).sum(1); s = (v * u).sum(1) + n; R = np.sqrt(np.maximum((r * r).sum(1) - z * z, 0))
        for i in range(4): k = (R >= RG[i]) & (R < RG[i + 1]) & (abs(s) < W); o[i].append((s[k], V[k]))
    res = []
    for q in o:
        s, V_ = (np.concatenate(x) for x in zip(*q))
        def nl(t): sg = math.exp(t[0]) * V_; f = 1 / (1 + math.exp(-t[1])); return -np.log((1 - f) * np.exp(-.5 * (s / sg) ** 2) / (sg * 2.5066282746) / erf(W / sg / 2 ** .5) + f / (2 * W)).mean()
        b = min((minimize(nl, (math.log(a), l), method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-9)) for a, l in ((1.2, -2.), (.8, -4.))), key=lambda m: m.fun); res.append(100 * math.exp(b.x[0]))
    return res
def score(x, e, lp, a, s): e2 = e ** 2 + .05 ** 2; y = x - lp; A = ((y / e2).sum() + a / s ** 2) / ((1 / e2).sum() + 1 / s ** 2); return math.sqrt(((y - A) ** 2 / e2).sum() + ((A - a) / s) ** 2)
def job(k): return widths(*move(**dict(k))[:2])
K = lambda **k: tuple(sorted(k.items()))
def grade(R, base):
    """score beyond no slow fall: for each halo weight and for the published draw or the mean of the 12 others, the row with the lowest score; the lowest of the four votes. Returns vote, its row, main row, all rows, and what two more rows (no vote) would do"""
    ln = lambda k: np.log(R[k]); no = ln(K()); L = {"main": ln(K(**base)) - no, "held share 3": ln(K(**base, held=3.)) - no, "push 0.5 Gyr late": ln(K(**base, ton=.5)) - no}; Lx = {}
    if K(**base, back=True) in R: Lx["back first"] = ln(K(**base, back=True)) - ln(K(back=True))
    vote, main, extra = [], [], []; T = {}
    for al, er in AL:
        a, s = .5 * math.log(al), .5 * er / al; X = []
        LL = dict(Lx, **({"halos times alpha": ln(K(**base, al=al)) - ln(K(al=al))} if K(**base, al=al) in R else {}))
        for k in range(13):
            N = [score(D[r, k, 0], D[r, k, 1], 0 * no, a, s) for r in range(5)]; q = {DR[r]: (score(D[r, k, 0], D[r, k, 1], L["main"], a, s), N[r]) for r in range(5)}; q.update({n: (score(D[0, k, 0], D[0, k, 1], L[n], a, s), N[0]) for n in list(L)[1:]}); b = lambda t: t[0] ** 2 - t[1] ** 2
            q2 = {n: (score(D[0, k, 0], D[0, k, 1], v, a, s), N[0]) for n, v in LL.items()}; w = min(q, key=lambda n: q[n][0]); w2 = min(q2, key=lambda n: q2[n][0]) if q2 else None; X.append((b(q[w]), b(q["main"]), b(q2[w2]) if w2 and q2[w2][0] < q[w][0] else b(q[w]), w, {n: b(t) for n, t in q.items()}))
        for pick, nm in ((X[:1], "published draw"), (X[1:], "mean of 12 draws")): f = lambda i: math.sqrt(max(np.mean([x[i] for x in pick]), 0)); vote.append((f(0), max(set(x[3] for x in pick), key=[x[3] for x in pick].count) + f", {nm}, weight {al}")); main.append(f(1)); extra.append(f(2)); T[al, nm] = {n: math.sqrt(max(np.mean([x[4][n] for x in pick]), 0)) for n in X[0][4]}
    v = min(vote); return dict(S=v[0], where=v[1], main=min(main), extra=min(extra), rows=T[min(T, key=lambda t: T[t]["main"])])
SETS = {"own curve": {}, "R 15 per cent larger": dict(rs=1.15), "stronger of point and filled halo": dict(cur="halo"), "sharp step at contact": dict(cur="step"), "R of the halo that light asks for": dict(rl=True)}
if __name__ == "__main__":
    B = {(n, f, y): dict(f=f, y0=y, **o) for n, o in SETS.items() for f in FT for y in YV}; J = {K(), K(back=True), K(eps=1.), K(eta=.007)} | {K(al=a) for a, _ in AL}
    for (n, f, y), b in B.items(): J |= {K(**b), K(**b, held=3.), K(**b, ton=.5)} | ({K(**b, back=True)} | {K(**b, al=a) for a, _ in AL} if n == "own curve" else set())
    for f in FT: J |= {K(f=f, never=True), K(f=f, never=True, held=3.), K(f=f, never=True, ton=.5), K(f=f, y0=.13, sgn=-1.), K(f=f, y0=.13, eps=1.), K(f=f, y0=.13, eta=.007), K(f=f, y0=50., eta=.02)}
    J = sorted(J, key=str)
    with ProcessPoolExecutor(4) as ex: R = dict(zip(J, ex.map(job, J, chunksize=4)))
    w0 = np.array(R[K()]); P("speeds without a clock by ring, km/s: " + " ".join(f"{x:.1f}" for x in w0) + "; WGH1's stored " + " ".join(f"{x:.1f}" for x in DAT["p"][0, 0, 0].mean(0)))
    for i, f in enumerate(FT): P(f"{f}, push that never ends over no push: " + " ".join(f"{x:.3f}" for x in np.array(R[K(f=f, never=True)]) / w0) + "; WGH1's stored " + " ".join(f"{x:.3f}" for x in (DAT["p"][i, 0, 1] / DAT["p"][i, 0, 0]).mean(0)))
    for f, t in zip(FT, (6.0, 6.4)): g = grade(R, dict(f=f, never=True)); ck(abs(g["S"] - t) < .35, f"{f}: a push that never ends scores {g['S']:.2f} (about {t} expected); main row {g['main']:.2f}; {g['where']}")
    w = np.abs(np.log(np.array(R[K(f="canonical", y0=50., eta=.02)]) / w0)).max(); P(f"y0 = 50 (D0 0.98 a0, tiny rims): largest change of a width {w:.4f} in ln")
    r, v, S = move(y0=1e6, rs=1e-9); r0, v0, _ = move(); ck(np.abs(r - r0).max() < 1e-6, f"no push (rims of size zero) moves pairs as without a clock: {np.abs(r - r0).max():.1e} kpc")
    for f in FT: a = np.log(np.array(R[K(f=f, y0=.13)]) / w0); q = np.log(np.array(R[K(f=f, y0=.13, sgn=-1.)]) / w0); ck(a.min() < 0 and q.max() > 0 and q.mean() > 0, f"{f} y0 .13: the push lowers speeds ({' '.join(f'{x:+.3f}' for x in a)} in ln), with its sign turned round they rise ({' '.join(f'{x:+.3f}' for x in q)})"); P(f"   the same with smoothing 1 kpc in place of 5: " + " ".join(f"{x:+.3f}" for x in np.log(np.array(R[K(f=f, y0=.13, eps=1.)]) / np.array(R[K(eps=1.)]))) + "; with steps three times shorter: " + " ".join(f"{x:+.3f}" for x in np.log(np.array(R[K(f=f, y0=.13, eta=.007)]) / np.array(R[K(eta=.007)]))))
    out = {}
    for f in FT:
        P(); m = [np.percentile(move(f=f, y0=y)[2], (16, 50, 84)).round() for y in YV]; P(f"{f}: R1 + R2 of the simulated pairs, kpc (16, 50, 84 per cent) by y0: " + "; ".join(f"{y:g}: {a[0]:.0f} {a[1]:.0f} {a[2]:.0f}" for y, a in zip(YV, m))); P("   from the halo light asks for, median: " + " ".join(f"{np.median(move(f=f, y0=y, rl=True)[2]):.0f}" for y in YV))
        for n in SETS:
            g = [grade(R, B[n, f, y]) for y in YV]; out[f"{f}|{n}"] = dict(weak=[x["S"] for x in g], main=[x["main"] for x in g]); P(f"{f} PAIRS, {n}: weakest " + " ".join(f"{x['S']:.2f}" for x in g) + " | main " + " ".join(f"{x['main']:.2f}" for x in g) + (" | with back first and halos times alpha let in " + " ".join(f"{x['extra']:.2f}" for x in g) if n == "own curve" else ""))
            if n == "own curve": P(f"   voting row: " + "; ".join(x["where"] for x in g)); [P(f"   y0 {y:g} rows: " + ", ".join(f"{k} {v:.2f}" for k, v in x["rows"].items())) for y, x in zip(YV, g)]
    json.dump(dict(y0=YV, pairs=out), open(HERE + "/b_pairs.json", "w"), indent=0); P("ALL PASS" if not BAD else f"{BAD} FAIL"); open(HERE + "/b_pairs.out", "w").write("\n".join(LG) + "\n")

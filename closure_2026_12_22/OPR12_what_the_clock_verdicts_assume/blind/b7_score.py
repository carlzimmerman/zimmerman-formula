"""Step 5: the scores. For every sky and clock: raw score of the main row; score beyond no slow fall (weakest row; published draw or mean of the 12 others; two halo weights); with KWH1's light and clusters."""
from b0 import *
P = Out("b7_score.out"); SK = ("ASIS", "FAST", "OUT", "HALF", "STRIP"); SRC = dict(ASIS=("asis", 0), FAST=("fast", 0), OUT=("asis", 1), HALF=("asis", 2), STRIP=("strip", 0)); RW = ("main", "z < 0.10", "third 0.6", "|dv| < 1500", "DESI redshifts only"); FRN = ("held 3", "late", "back"); AL = ((.876, .127), (.852, .112)); word = lambda s: "RULED OUT" if s >= 5 else "STRAINED" if s >= 3 else "ALLOWED"; W3 = lambda t: "SHUT" if t >= 5 else "STRAINED" if t >= 3 else "OPEN"
def S(x, e, lp, al, er):
    """least chi-square over a common ln A with prior ln A = ln(alpha)/2 +- error/(2 alpha), 5 per cent added per ring"""
    a, s = .5 * math.log(al), .5 * er / al; v = e ** 2 + .0025; C = np.diag(v) + s ** 2; y = x - lp - a; return math.sqrt(y @ np.linalg.solve(C, y))
MV = {k: {n: v for p in (0, 1) for n, v in np.load(BIG + f"/move_{k}_{p}.npz").items()} for k in ("asis", "fast", "strip")}
KL = json.load(open(UP + "/KWH1_whole_halo_of_the_soft_clock/kwh1_light_real.json")); LI = {(f, m): KL["light"][f]["0.5"][KL["mu"].index(m)] for f in FT for m in (3.5, 5., 6.3, 8., 10.)}; CLU = {}
f_ = None
for l in open(UP + "/KWH1_whole_halo_of_the_soft_clock/kwh1_joint.out"):
    if l.startswith(("canonical:", "alt:")): f_ = l.split(":")[0]
    c = l.split("|")
    if len(c) == 6 and c[0].split()[0] == "0.5": CLU[f_, float(c[0].split()[1])] = float(c[4])
CL = [(1, 0.), (1, 2.), (1, 3.5)] + [(2, m) for m in (3.5, 5., 6.3, 8., 10.)]; RES = {}
def full(sky, f, kd, m, how="pick"):
    src, u = SRC[sky]; Q = MV[src]; X = np.load(BIG + f"/ratio_{sky}.npz")["X"]; g = lambda n, k: np.log(Q[n][k, u]); key = f"{f}|{kd}|{m:g}|"; o = np.zeros(4); opt = []; main = None
    for al, er in AL:
        ex = []
        for k in range(13):
            lp = g(key + "main", k) - g("none|main", k); R = [(n, S(X[r, k, 0], X[r, k, 1], lp, al, er), S(X[r, k, 0], X[r, k, 1], o, al, er)) for r, n in enumerate(RW)]
            for n in FRN: l2 = g(key + n, k) - g("none|back" if n == "back" else "none|main", k); R.append((n, S(X[0, k, 0], X[0, k, 1], l2, al, er), R[0][2]))
            R.append(("alpha", S(X[0, k, 0], X[0, k, 1], g(key + str(al), k) - g(f"none|{al}", k), al, er), R[0][2]))
            if k == 0 and al == .876: main = R[0][1]
            w = min(R, key=lambda t: t[1]) if how == "pick" else min(R, key=lambda t: t[1] ** 2 - t[2] ** 2); ex.append((w[1] ** 2 - w[2] ** 2, w[0], w[1]))
        opt.append((max(ex[0][0], 0) ** .5, ex[0][1], "published draw", al)); opt.append((max(np.mean([e[0] for e in ex[1:]]), 0) ** .5, "", "other draws", al))
    return main, min(opt), opt
P("speeds, DESI over sky, rings 50-100, 100-200, 200-350, 350-500 kpc, published draw +- error | mean of the other 12 draws; no slow fall: raw score main row; worst row; word")
for s in SK:
    X = np.load(BIG + f"/ratio_{s}.npz")["X"]; n = [[S(X[r, k, 0], X[r, k, 1], np.zeros(4), *AL[0]) for k in range(13)] for r in range(5)]; P(f"  {s:5s} " + " ".join(f"{math.exp(a):.3f}+-{b:.3f}" for a, b in zip(X[0, 0, 0], X[0, 0, 1])) + " | " + " ".join(f"{math.exp(a):.3f}" for a in X[0, 1:, 0].mean(0)) + f"; {n[0][0]:.2f}, others {np.mean(n[0][1:]):.2f}; worst {max(max(x[0], np.mean(x[1:])) for x in n):.2f}; {word(max(max(x[0], np.mean(x[1:])) for x in n))}")
z = np.load(EXT + "/wgh1/score.npz"); X = np.load(BIG + "/ratio_ASIS.npz")["X"]; P(f"check: ASIS ratios against WGH1's stored ones: largest difference in ln {np.abs(X[:, :, 0] - z['D'][:, :, 0]).max():.1e}, in error {np.abs(X[:, :, 1] - z['D'][:, :, 1]).max():.1e}")
P("what the clock does to the moved pairs (ln speed with over without, main row, published draw), rings 1 to 4")
for f in FT:
    for kd, m in CL: P(f"  {f} {'one stiffness' if kd == 1 else 'KWH1 clock'} {m:g}: " + " | ".join(s + " " + " ".join(f"{x:+.2f}" for x in np.log(MV[SRC[s][0]][f'{f}|{kd}|{m:g}|main'][0, SRC[s][1]] / MV[SRC[s][0]]['none|main'][0, SRC[s][1]])) for s in SK))
WG = {("canonical", 0.): 7.00, ("canonical", 2.): 5.62, ("canonical", 3.5): 4.75, ("alt", 0.): 7.18, ("alt", 2.): 5.78, ("alt", 3.5): 4.87}; KP = json.load(open(UP + "/KWH1_whole_halo_of_the_soft_clock/kwh1_pairs_run.json"))
for f in FT:
    P(""); P(f"{f}: raw main row / beyond no slow fall (weakest row and draw), word on the second")
    for kd, m in CL:
        L = []
        for s in SK: a, b, c = full(s, f, kd, m); b2 = full(s, f, kd, m, "min")[1]; RES[f"{f}|{kd}|{m:g}|{s}"] = dict(main=a, beyond=b[0], row=b[1] or b[2], least=b2[0], four=[x[0] for x in c]); L.append(f"{s} {a:.2f} / {b[0]:.2f} {word(b[0])}")
        P(f"  {'one stiffness' if kd == 1 else 'KWH1 clock'} {m:g}: " + "; ".join(L))
    P("  checks of ASIS: WGH1's main rows off by " + " ".join(f"{RES[f'{f}|1|{m:g}|ASIS']['main'] - WG[f, m]:+.2f}" for m in (0., 2., 3.5)) + "; KWH1's pair scores off by " + " ".join(f"{RES[f'{f}|2|{m:g}|ASIS']['beyond'] - KP['S'][f + '|0.5'][KP['mu'].index(m)]:+.2f}" for m in (3.5, 5., 6.3, 8., 10.)))
    P("  KWH1's clock with light, T (word), then with clusters too, T3 (word)")
    for m in (3.5, 5., 6.3, 8., 10.):
        T = {s: math.hypot(LI[f, m], RES[f"{f}|2|{m:g}|{s}"]["beyond"]) for s in SK}; P(f"  mu {m:g}: light {LI[f, m]:.2f}, clusters {CLU[f, m]:.2f}; " + "; ".join(f"{s} {T[s]:.2f} {W3(T[s])}, {math.hypot(T[s], CLU[f, m]):.2f} {W3(math.hypot(T[s], CLU[f, m]))}" for s in SK))
    P("  best over mu: " + "; ".join(f"{s} T {min(x := [math.hypot(LI[f, m], RES[f'{f}|2|{m:g}|{s}']['beyond']) for m in (3.5, 5., 6.3, 8., 10.)]):.2f} {W3(min(x))}, T3 {min(y := [math.hypot(a, CLU[f, m]) for a, m in zip(x, (3.5, 5., 6.3, 8., 10.))]):.2f} {W3(min(y))}" for s in SK))
P(""); P("the weakest row chosen by least excess instead of least raw score (stricter reading of 'weakest'):")
for f in FT: P(f"  {f}: " + "; ".join(f"{'one' if kd == 1 else 'KWH1'} {m:g}: " + " ".join(f"{RES[f'{f}|{kd}|{m:g}|{s}']['least']:.2f}" for s in SK) for kd, m in CL))
P("which row was weakest: " + "; ".join(f"{k} {v['row']}" for k, v in RES.items() if "HALF" in k or "OUT" in k)); json.dump(RES, open(HERE + "/b7_score.json", "w"), indent=0); P.close()

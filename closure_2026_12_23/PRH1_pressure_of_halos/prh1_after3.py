"""PRH1, AFTER the reading, no vote: as prh1_after2.py part 1, but the boxes' companions are thinned at random until systems hold as many as the sky's (fewer companions make the median jump more by chance alone).
python3 -B -W ignore prh1_after3.py -> prh1_after3.out"""
from prh1_after2 import *
def tjob(a):
    D = load(*a); g = np.random.default_rng(4); r0 = g.random(len(D["I"])); o = {}
    for c, want in ((2, SKY[2][2]), (3, SKY[3][2])):
        S0 = float(solve(reduce(D, c), None, MAIN, e=np.array(NE[c]["e"]))["lnS"]); best = None
        for t in np.arange(.4, 1.01, .05):
            k = r0 < t; T = dict(D, I=D["I"][k], R=D["R"][k], vs=D["vs"][k]); q, z, n = hosts(T, c); w = D["wz"][q]; nn = (w * n).sum() / w.sum()
            if best is None or abs(nn - want) < abs(best[1] - want): best = (float((w * n * z).sum() / (w * n).sum()), float(nn), float(t))
        o[c] = (S0, *best)
    return a, o
def one(kind, nm, noise, c): D = load(kind, nm, noise); q, z, n = hosts(D, c); w = D["wz"][q] * n; g = np.random.default_rng(1); b = [(lambda i: (w[i] * z[i]).sum() / w[i].sum())(g.integers(0, len(z), len(z))) for _ in range(300)]; return (w * z).sum() / w.sum(), np.std(b), w.sum() / D["wz"][q].sum(), float(solve(reduce(D, c))["lnS"])
SKY = {2: (0.796, 0.058, 7.3), 3: (0.623, 0.049, 10.0)}                                     # prh1_after2.out
if __name__ == "__main__":
    NO = (.12, .2, .3, .4); L = []; say = lambda s: (P(s), L.append(s)); LS = {2: np.log(1.824), 3: np.log(1.637)}; ER = {2: .111, 3: .146}
    with ProcessPoolExecutor(4) as e: R = dict(e.map(tjob, [("box", n, x) for n in ("um", "tng") for x in NO]))
    for c in (2, 3):
        m, s, nn = SKY[c]; say(f"class {EB[c]} to {EB[c + 1]}: sky swing {m} +- {s}, {nn} companions per system, S sky {np.exp(LS[c]):.3f}")
        for n in ("um", "tng"):
            v = [R[("box", n, q)][c] for q in NO]; x, y = np.array([q[1] for q in v]), np.array([q[0] for q in v]); out = [np.interp(m + d * s, x, y) for d in (-1, 0, 1)]; say(f"   {n}: thinned to {[round(q[2], 1) for q in v]}, swing {np.round(x, 3).tolist()}, S0 {np.round(np.exp(y), 2).tolist()} -> " + (f"S0 at the sky's swing {np.exp(out[1]):.2f} ({np.exp(out[0]):.2f} to {np.exp(out[2]):.2f}); S' {np.exp(LS[c] - out[1]):.3f}, ln S' {LS[c] - out[1]:+.3f} +- {np.hypot(ER[c], (out[2] - out[0]) / 2):.3f}" if m < x.max() else f"never swings as much as the sky; at its largest S' {np.exp(LS[c] - y[-1]):.3f}"))
    open(HERE + "/prh1_after3.out", "w").write("\n".join(L) + "\n")

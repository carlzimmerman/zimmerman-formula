#!/usr/bin/env python3
"""WBM10, after the reading, no vote: wbm10_model.py again, taught ONLY by pairs with a strong pull (above 4 a0, wide and close lists), and with every made-up sky of Newton and of the law sent through the same steps.
  python3 -B wbm10_model2.py FOOT gain      which properties count among strong pairs; deciles of the effect
  python3 -B wbm10_model2.py FOOT share     the weak pairs freed of what the strong ones teach; 40 skies of each gravity"""
import sys
FT, WHAT = sys.argv[1], sys.argv[2]
from wbm10_read import *
f = FT; X = Foot(f); D = Data(); LS = L9.SAM; V = {l: D.real(l, "all") for l in LS}; Q = {}
for l in LS:
    p = dict(D.P[l]); mu = 5 * np.log10(p["dist"] / 10); p["g1"], p["g2"] = p["MGb"] + mu, p["MGf"] + mu; p["sv"] = p["lnerr"] + np.log(4.74047 * p["dist"] / 1e3); p["vc"] = np.log(29.7847 * np.sqrt(p["M"] / (p["sep"] * 1e3))); p["rel"] = p["sv"] - p["vc"]; p["lsep"] = np.log(p["sep"]); n = len(p["M"]); p["zone"] = np.full(n, float(l[-1] == "R")); p["y"] = p["gN"] / A0[f]; p["list"] = np.full(n, LS.index(l)); p["m"] = D.m[l]; Q[l] = p
P = {k: np.concatenate([Q[l][k] for l in LS]) for k in ("MGb", "MGf", "xb", "xf", "dist", "lnerr", "ruwe", "g1", "g2", "rel", "sv", "vc", "lsep", "zone", "y", "list", "m")}; up = P["y"] > 4; wide = P["list"] < 2; wk = (P["y"] < 1) & wide; st = up & wide; zn = {"U": P["zone"] == 0, "R": P["zone"] == 1}
R = np.log(np.concatenate([V[l] for l in LS])) - P["m"]; A2 = np.polynomial.polynomial.polyvander2d((P["g1"] - 14) / 2, (P["g2"] - 16) / 2, [4, 4])


def lad(C, y, w=None, it=30):
    w = np.ones(len(y)) if w is None else w; q = np.linalg.lstsq(C, y, rcond=None)[0]; I = 1e-6 * np.eye(C.shape[1])
    for _ in range(it): v = w / np.maximum(abs(y - C @ q), 3e-2); q = np.linalg.solve((C * v[:, None]).T @ C + I, (C * v[:, None]).T @ y)
    return q


P["errx"] = P["lnerr"] - A2 @ lad(A2[up], P["lnerr"][up]); NM = dict(MGb="brightness, brighter", MGf="brightness, fainter", xb="redness, brighter", xf="redness, fainter", dist="distance", errx="error too large for the stars' magnitudes", ruwe="image quality (RUWE)", rel="error over orbital speed", lsep="separation", sv="error in km/s", vc="orbital speed")


def basis(k):
    x = P[k]; c = np.quantile(x[st if k == "rel" else up], [.01, .2, .4, .6, .8, .98]); x = np.clip(x, c[0], c[-1]); s = c[-1] - c[0]; return np.stack([(x - c[0]) / s] + [np.maximum(x - t, 0) / s for t in c[1:-1]], 1)


B = {k: basis(k) for k in NM}; L0 = np.stack([np.ones(len(up)), P["zone"]], 1); mat = lambda ks: np.concatenate([L0] + [B[k] for k in ks], 1); KIND = ["MGb", "MGf", "xb", "xf", "ruwe", "errx"]
if WHAT == "gain":
    def cv(ks, y=R):
        C = mat(ks); s = []
        for i in range(5): t = up & (fold != i); h = up & (fold == i); s.append(np.abs(y[h] - C[h] @ lad(C[t], y[t])))
        return sum(q.sum() for q in s)
    sky = np.log(np.concatenate([D.sky("main", l, "N")[5] for l in LS]).astype(float)) - P["m"]; T = {}
    for rep in range(2):
        fold = np.random.default_rng(rep).integers(0, 5, len(up)); b, k0 = cv([]), cv(KIND)
        for k in ("rel", "sv", "vc", "lsep", "dist"): T.setdefault(k, []).append((b - cv([k]), k0 - cv(KIND + [k]), cv(KIND, sky) - cv(KIND + [k], sky)))
    print(f, "strong pairs, both lists:", int(up.sum()), " gain in pairs not used, alone | after the kind of star | the same on a Newton sky with nothing in it")
    for k, v in T.items(): print("   %-30s %+6.1f | %+6.1f | %+6.1f" % (NM[k], *np.mean(v, 0)))
    d = np.arange(1, 10) / 10; C = mat(KIND); r = R - C @ lad(C[up], R[up]); print("   deciles of r, freed of the kind of star: error over speed above 4.5 per cent minus below 2 per cent")
    for nm, m in (("wide strong", st), ("close", up & ~wide)):
        hi, lo = m & (P["rel"] > np.log(.045)), m & (P["rel"] < np.log(.02)); g = np.random.default_rng(1); o = np.quantile(r[hi], d) - np.quantile(r[lo], d); e = np.std([np.quantile(g.choice(r[hi], hi.sum()), d) - np.quantile(g.choice(r[lo], lo.sum()), d) for _ in range(100)], 0); s = np.mean([np.quantile(q[hi], d) - np.quantile(q[lo], d) for q in [np.log(np.concatenate([D.sky("main", l, "N")[i] for l in LS]).astype(float)) - P["m"] for i in range(30)]], 0)
        print("   %-12s" % nm, " ".join("%+.2f(%.2f)" % x for x in zip(o - s, e)), " pairs", int(hi.sum()), int(lo.sum()))
else:
    n = 40; S = {h: [np.log(np.concatenate([D.sky("main", l, g)[i] for l in LS]).astype(float)) - P["m"] for i in range(n)] for h, g in (("N", "N"), ("B", "B_" + f))}; one_ = np.ones(len(up)); g = np.random.default_rng(9); print(f, "share left to the weak pairs over all strong wide pairs, both freed of what strong pairs teach; skies treated alike")
    SETS = {"nothing": [], "kind of star": KIND, "error over orbital speed": ["rel"], "kind of star and error over speed": KIND + ["rel"], "kind of star, error in km/s": KIND + ["sv"], "kind of star, orbital speed": KIND + ["vc"]}
    for nm, ks in SETS.items():
        C = mat(ks)

        def one(y, w=one_):
            r = y - C @ lad(C[up], y[up], w[up], 15); return {z: float(wmed(r[wk & zn[z]], w[wk & zn[z]]) - wmed(r[st & zn[z]], w[st & zn[z]])) for z in "UR"}
        v = one(R); N, Bs = ({z: np.array([x[z] for x in q]) for z in "UR"} for q in ([one(y) for y in S[h]] for h in "NB")); b = [one(R, g.exponential(size=len(up))) for _ in range(20)]; q = L9.share(f, v, N, Bs, "match", {z: float(np.std([x[z] for x in b], ddof=1)) for z in "UR"})
        print("   %-36s %+.2f +- %.2f (statistics %.2f; from Newton %+.1f, from the law %+.1f)   near %+.2f far %+.2f   law minus Newton on skies %.3f / %.3f" % (nm, *[q["all"][k] for k in ("A", "err", "stat", "zN", "zB")], q["near"]["A"], q["far"]["A"], *(Bs[z].mean() - N[z].mean() for z in "UR")), flush=True)

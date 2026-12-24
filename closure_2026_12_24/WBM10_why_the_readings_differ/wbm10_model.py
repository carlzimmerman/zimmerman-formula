#!/usr/bin/env python3
"""WBM10, after the reading, no vote: which properties the excess r of pairs with a pull above a0 hangs on, and what that leaves for the weak pairs.  python3 -B wbm10_model.py FOOT
r = level + smooth curves (additive median regression) on all pairs above a0 of all four lists. Error split in two: how large it is for the stars' own magnitudes (a bad fit, a hidden star) and the error over the orbital speed (noise).
 1. loss of fit in pairs not used, when one property is left out of the full set, and when one alone is put in
 2. the weak pairs freed of what the others teach: share by the plain ratio of middles over all strong pairs, for several sets of properties; errors: resampling of all pairs, systematic errors as registered"""
from wbm10_read import *
f = sys.argv[1]; X = Foot(f); D = Data(); LS = L9.SAM; V = {l: D.real(l, "all") for l in LS}; Q = {}
for l in LS:
    p = dict(D.P[l]); mu = 5 * np.log10(p["dist"] / 10); p["g1"], p["g2"] = p["MGb"] + mu, p["MGf"] + mu; p["rel"] = p["lnerr"] + np.log(4.74047 * p["dist"] / 1e3) - np.log(29.7847 * np.sqrt(p["M"] / (p["sep"] * 1e3))); p["lsep"] = np.log(p["sep"]); p["r"] = D.r(l, V[l]); p["zone"] = np.full(len(p["M"]), float(l[-1] == "R")); p["y"] = p["gN"] / A0[f]; p["list"] = np.full(len(p["M"]), LS.index(l)); Q[l] = p
P = {k: np.concatenate([Q[l][k] for l in LS]) for k in ("MGb", "MGf", "xb", "xf", "dist", "lnerr", "ruwe", "g1", "g2", "rel", "lsep", "r", "zone", "y", "list")}
A2 = np.polynomial.polynomial.polyvander2d((P["g1"] - 14) / 2, (P["g2"] - 16) / 2, [4, 4]); up = P["y"] > 1


def lad(C, y, w=None, it=40):
    w = np.ones(len(y)) if w is None else w; q = np.linalg.lstsq(C, y, rcond=None)[0]; I = 1e-6 * np.eye(C.shape[1])
    for _ in range(it): v = w / np.maximum(abs(y - C @ q), 3e-2); q = np.linalg.solve((C * v[:, None]).T @ C + I, (C * v[:, None]).T @ y)
    return q


P["errx"] = P["lnerr"] - A2 @ lad(A2[up], P["lnerr"][up]); NM = dict(MGb="brightness, brighter", MGf="brightness, fainter", xb="redness, brighter", xf="redness, fainter", dist="distance", errx="error too large for the stars' magnitudes", ruwe="image quality (RUWE)", rel="error over orbital speed", lsep="separation")


def basis(x, on):
    c = np.quantile(x[on], [.01, .2, .4, .6, .8, .97]); x = np.clip(x, c[0], c[-1]); s = c[-1] - c[0]; return np.stack([(x - c[0]) / s] + [np.maximum(x - t, 0) / s for t in c[1:-1]], 1)


B = {k: basis(P[k], up if k != "rel" else np.ones(len(up), bool)) for k in NM}; L0 = np.stack([np.ones(len(up)), P["zone"]], 1); mat = lambda ks: np.concatenate([L0] + [B[k] for k in ks], 1); fold = np.random.default_rng(3).integers(0, 5, len(up)); ALL = list(NM)


def cv(ks):
    C = mat(ks); s = 0.
    for i in range(5): t = up & (fold != i); h = up & (fold == i); s += np.abs(P["r"][h] - C[h] @ lad(C[t], P["r"][t])).sum()
    return s


base, full = cv([]), cv(ALL); print(f, "pairs above a0:", int(up.sum()), " 1. gain in pairs not used (sum of |left over|; 1 to 2 is noise): everything %.1f" % (base - full))
for k in ALL: print("   %-42s alone %+6.1f    lost if left out %+6.1f" % (NM[k], base - cv([k]), cv([a for a in ALL if a != k]) - full), flush=True)
KIND = ["MGb", "MGf", "xb", "xf", "ruwe", "errx"]; SETS = {"nothing": [], "brightness": ["MGb", "MGf"], "brightness, redness": KIND[:4], "kind of star (those, image quality, error for magnitude)": KIND, "kind of star and distance": KIND + ["dist"], "error over orbital speed alone": ["rel"], "kind of star and error over speed": KIND + ["rel"], "everything but separation": KIND + ["dist", "rel"]}
print("2. share left to the weak pairs over all strong pairs, both freed of the same curves"); g = np.random.default_rng(9)
N, Bs = ({z: X.J["main", h][z, "weak"] - X.J["main", h][z, "ref"] for z in "UR"} for h in "NB"); wk = P["y"] < 1; wide = P["list"] < 2; st = (P["y"] > 4) & wide; zn = {"U": P["zone"] == 0, "R": P["zone"] == 1}
for nm, ks in SETS.items():
    C = mat(ks)

    def one(w):
        r = P["r"] - C @ lad(C[up], P["r"][up], w[up], 25); return {z: wmed(r[wk & zn[z]], w[wk & zn[z]]) - wmed(r[st & zn[z]], w[st & zn[z]]) for z in "UR"}
    v = one(np.ones(len(up))); b = [one(g.exponential(size=len(up))) for _ in range(24)]; q = L9.share(f, v, N, Bs, "match", {z: float(np.std([x[z] for x in b], ddof=1)) for z in "UR"}); print("   %-58s %+.2f +- %.2f (from Newton %+.1f, from the law %+.1f)   near %+.2f far %+.2f" % (nm, *[q["all"][k] for k in ("A", "err", "zN", "zB")], q["near"]["A"], q["far"]["A"]), flush=True)

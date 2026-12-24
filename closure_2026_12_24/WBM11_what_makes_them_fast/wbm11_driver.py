#!/usr/bin/env python3
"""WBM11, after the readings, no vote: what does the rise follow?  The ratio is error x distance x sqrt(separation / mass).  Middle ln speed of the strong pairs against the four parts at once (median regression, per factor e), real minus made-up Newton skies without hidden stars.
If the error of motion did it, all four slopes would stand as 1 : 1 : 0.5 : -0.5.   python3 -B wbm11_driver.py"""
from wbm11_lib import *
S = np.load(os.path.join(OUT, "stars.npz")); Z = np.load(os.path.join(EXT, "wbm5/sky_nohidden.npz")); T7 = [np.load(os.path.join(OUT, "wide_sky7_%02d.npy" % i)) for i in (0, 3, 6, 9)]; T7 = np.concatenate([np.atleast_2d(t) for t in T7]).astype(float)


def reg(X, y, n=40):
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    for _ in range(n): w = 1 / np.maximum(abs(y - X @ b), .02); b = np.linalg.solve((X.T * w) @ X, (X.T * w) @ y)
    return b


def feats(p, k): L = lambda x: np.log(x[k]) - np.log(x[k]).mean(); er = p["ratio"] / (p["d"] * np.sqrt(p["sep"] / p["M"])); return [L(er), L(p["d"]), L(p["sep"]), L(p["M"])]


print("slopes on:  error of motion | distance | separation | mass      (then: on the ratio alone; boost of the canonical law in ln speed, small against large ratio)")
for ls in (("U",), ("R",), ("cU", "cR"), ("N",)):
    P = {l: load(l, S) for l in ls}; K = {l: np.flatnonzero(P[l]["strong"]) for l in ls}; F = [np.concatenate(x) for x in zip(*(feats(P[l], K[l]) for l in ls))]; D = [np.concatenate([np.full(len(K[l]), float(l == m)) for l in ls]) for m in ls]; X = np.stack(D + F, 1); rt = np.concatenate([np.log(P[l]["ratio"][K[l]]) for l in ls]); X1 = np.stack(D + [rt - rt.mean()], 1); m = len(ls)
    y = np.log(np.concatenate([(P[l]["v"] / P[l]["vc"])[K[l]] for l in ls])); sky = np.log(np.concatenate([(T7 if l == "N" else Z[l + "|N"][:32].astype(float))[:, K[l]] for l in ls], 1)); B = np.array([reg(X, s)[m:] for s in sky]); B1 = np.array([reg(X1, s)[m] for s in sky]); r = reg(X, y)[m:] - B.mean(0); print("%-24s" % " + ".join(NAME[l] for l in ls), " | ".join("%+.3f +- %.3f" % q for q in zip(r, B.std(0, ddof=1))), "   ratio alone %+.3f +- %.3f" % (reg(X1, y)[m] - B1.mean(), B1.std(ddof=1)), end="  ")
    if ls[0] != "N": q = np.median(rt); b = np.log(np.concatenate([Z[l + "|B_canonical"][:32].astype(float)[:, K[l]] for l in ls], 1)); print("boost %+.3f %+.3f" % tuple(np.median(b[:, k], 1).mean() - np.median(sky[:, k], 1).mean() for k in (rt < q, rt >= q)))
    else: print()

#!/usr/bin/env python3
"""WBM12 part B: slope of ln speed on ln mass (error, distance, separation free), real minus made-up Newton pairs, before and after the measured masses.
python3 -B wbm12_B.py LIST   (U, R, close = cU + cR, N, cN); then: python3 -B wbm12_B.py sum"""
import json, sys
from wbm12_corr import *
nm = sys.argv[1]; SET = {"U": ("U",), "R": ("R",), "close": ("cU", "cR"), "N": ("N",), "cN": ("cN",)}
L = lambda x: np.log(x) - np.log(x).mean()


def matrix(P, K, lnm):
    F = [np.concatenate(x) for x in zip(*([L((P[l]["ratio"] / (P[l]["d"] * np.sqrt(P[l]["sep"] / P[l]["M"])))[K[l]]), L(P[l]["d"][K[l]]), L(P[l]["sep"][K[l]]), lnm[l][K[l]] - lnm[l][K[l]].mean()] for l in P))]
    D = [np.concatenate([np.full(len(K[l]), float(l == m)) for l in P]) for m in P]
    return np.stack(D + F, 1)


if nm != "sum":
    ls = SET[nm]; tr = track(); S = np.load(os.path.join(EXT, "wbm11/stars.npz")); P = {l: pairs(tr, l, S) for l in ls}; K = {l: np.flatnonzero(P[l]["strong"]) for l in ls}; m = len(ls); g = np.random.default_rng(12); lnM = {l: np.log(P[l]["M"]) for l in ls}; Z = np.load(os.path.join(EXT, "wbm5/sky_nohidden.npz"))
    if nm == "N":
        sky = {"N": np.concatenate([np.atleast_2d(np.load(os.path.join(EXT, "wbm11/wide_sky7_%02d.npy" % i))) for i in (0, 3, 6, 9)]).astype(float)}
    elif nm == "cN":                                                      # no stored skies: Newton's scaled speeds, the pair's own error, the pair finder's cut
        ok = L11.load("cU", S)["ratio"] < .01; pl = Z["cU|N"][:20].astype(float)[:, ok].ravel(); sky = {"cN": np.array([L11.make(P["cN"], 1., pl, g)[0] for _ in range(24)])}
    else:
        sky = {l: Z[l + "|N"][:32].astype(float) for l in ls}
    y = {l: np.log(P[l]["v"] / P[l]["vc"]) for l in ls}; X = matrix(P, K, lnM); cat = lambda q: np.concatenate([q[l][K[l]] for l in ls])
    sk = np.log(np.concatenate([sky[l][:, K[l]] for l in ls], 1)); B = np.array([med(X, s, n=40) for s in sk]); base, sd = B[:, m:].mean(0), B[:, m:].std(0, ddof=1); lv = B[:, :m].mean(0); out = {}
    r0 = med(X, cat(y)); bt = np.std([med(X, cat(y), g.exponential(size=len(X)), 25)[m + 3] for _ in range(24)], ddof=1); out["before"] = dict(slope=r0[m + 3] - base[3], err=float(sd[3]), boot=float(bt), level=(r0[:m] - lv).tolist())

    def after(kind="main", steps=STEP_, colour=0.):
        c = {l: pair_lnr(P[l], kind, steps, colour) for l in ls}; r = med(matrix(P, K, {l: lnM[l] + c[l] for l in ls}), cat({l: y[l] - c[l] / 2 for l in ls}), n=40); return r[m + 3] - base[3], (r[:m] - lv).tolist()
    for kind, col in (("main", 0.), ("on", 0.), ("shape", 0.), ("speeds", 0.), ("colour", .48)):
        a = after("main" if kind == "colour" else kind, colour=col); out[kind] = dict(slope=a[0], level=a[1])
    out["main"]["step_err"] = float(np.std([after(steps=STEP_ + g.normal(size=7) * ERR)[0] for _ in range(32)], ddof=1)); out["n"] = len(X); json.dump(out, open("wbm12_B_%s.json" % nm, "w"), indent=1)
    print("%-6s pairs %6d  before %+.3f +- %.3f (resampled %.3f)  after:" % (nm, len(X), out["before"]["slope"], sd[3], bt), "  ".join("%s %+.3f" % (k, out[k]["slope"]) for k in ("main", "on", "shape", "speeds", "colour")), " error from the steps %.3f | level before" % out["main"]["step_err"], np.round(out["before"]["level"], 3), "after", np.round(out["main"]["level"], 3))
else:
    J = {n: json.load(open("wbm12_B_%s.json" % n)) for n in SET}; x0 = sum((J[n]["before"]["slope"] / J[n]["before"]["err"]) ** 2 for n in SET); e = {n: np.hypot(J[n]["before"]["err"], J[n]["main"]["step_err"]) for n in SET}
    for k in ("main", "on", "shape", "speeds", "colour"):
        x1 = sum((J[n][k]["slope"] / e[n]) ** 2 for n in SET); w = "THE TREND GOES" if x1 < 11.1 and x1 < x0 / 2 else "THE MASSES DO NOT FIT THE PAIRS" if x1 > x0 and x1 > 11.1 else "IN PART"; print("%-7s chi2 of five slopes: before %.1f, after %.1f: %s" % (k, x0, x1, w))

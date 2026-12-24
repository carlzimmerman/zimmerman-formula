#!/usr/bin/env python3
"""WBM2, afterwards, no vote: two unfavourable choices at once, one more law of orbit sizes, and what the directions say about each orbit shape.
  python3 -B after_wbm2.py OUT NPROC    -> wbm2_after.json        Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import json, os
import multiprocessing as mp
import numpy as np
from scipy.optimize import minimize_scalar
import wbm2 as X
import read_wbm2 as V

X.CASES.update({"published, steeper": dict(shape="published", size="steeper"), "published, outside sizes": dict(shape="published", size="outside"), "published, raw sizes": dict(shape="published", size="raw"),
                "measured, outside sizes": dict(size="outside"), "other sample, steeper": dict(shape="cross", size="steeper"), "one shape, steeper": dict(shape=1.35, size="steeper")})
NEW = list(X.CASES)[-6:]
_sized = X.draw_sized


def sized(pool, s, alpha, rng, lo, size):
    """'outside': the law of the draft zenodo 25219862, slope 1.40 at 0.8 kAU, 1.60 at 3 kAU, 1.80 at 12 kAU: a^-1.6 exp(-0.072 ln^2(a / 3 kAU))."""
    if size != "outside":
        return _sized(pool, s, alpha, rng, lo, size)
    out = X.draw(pool, s, alpha, rng, lo); todo = np.arange(len(s))
    for _ in range(200):
        a = s[todo] / pool["u"][out[todo]]; todo = todo[rng.random(len(todo)) > np.exp(-.072 * np.log(a / 3) ** 2)]
        if not len(todo):
            break
        out[todo] = X.draw(pool, s[todo], alpha[todo], rng, lo)
    return out


X.draw_sized = sized


def shapes(out):
    """chi2 of the mean directions (16 bins, near and far, close and wide) for each orbit shape."""
    Z = np.load(os.path.join(out, "pairs.npz")); X.set_ls(Z); T = json.load(open(os.path.join(out, "templates.json"))); Q = json.load(open(os.path.join(X.HERE, "wbm2_shapes.json")))["q"]

    def chi(at, v, use=("U", "R", "cU", "cR")):
        c = 0
        for s in use:
            for j, (m, e, n) in enumerate(Q[s]):
                a = np.clip(np.interp(X.GL["ls"][s][j], at, v), 0, 3); c += ((np.interp(a, X.TAL, np.array(T[s])[:, j]).mean() - m) / e) ** 2
        return float(c)
    J = json.load(open(os.path.join(X.HERE, "wbm2_shapes.json"))); one = minimize_scalar(lambda a: chi(X.CORNER, np.full(4, a)), bounds=(.5, 2.5), method="bounded")
    return {"measured (4 numbers fitted)": chi(X.CORNER, J["all"]["corners"]), "published (none fitted)": chi(X.PUB[0], X.PUB[1]), "published, last bin 1 error lower": chi(X.PUB[0], X.PUB[1] - np.array([0, 0, 0, .145])), "one shape, best %.2f (1 fitted)" % one.x: one.fun, "thermal": chi(X.CORNER, np.ones(4)),
            "wide pairs only, published": chi(X.PUB[0], X.PUB[1], ("U", "R")), "wide pairs only, measured": chi(X.CORNER, J["all"]["corners"], ("U", "R"))}


def main(out, nproc):
    J = dict(directions=shapes(out)); print("chi2 of the directions, 16 bins (wide only: 10):")
    for k, v in J["directions"].items():
        print("  %-36s %.1f" % (k, v))
    Z = X.setup(out, ("U", "R")); X.GL["J"] = json.load(open(os.path.join(X.HERE, "wbm2_shapes.json"))); G = {}
    for s in "UR":
        c = {k: Z["%s_main|%s" % (s, k)] for k in X.W.COLS}; gN, vt = X.W.arr(c); G[s] = X.gammas(gN, vt, 32)
    with mp.get_context("fork").Pool(nproc) as P:
        for case in NEW:
            jobs = [(case, s, k, g) for k in range(X.NSKY) for g in X.GRAV for s in "RU"]; r = P.map(X.sjob, jobs, chunksize=1); S = {}
            for (_, s, k, g), x in zip(jobs, r):
                for f in x["g"]:
                    S.setdefault((s, g[0], f), []).append(x["g"][f][0])
            z = {}
            for f in X.FOOTS:
                g = {s: G[s][f][0] for s in "UR"}; rn, en, _ = V.joint(g, {s: np.array(S[s, "N", f]) for s in "UR"}, f, "UR"); rb, eb, _ = V.joint(g, {s: np.array(S[s, "B", f]) for s in "UR"}, f, "UR"); z[f] = dict(zN=round(rn / en, 2), zB=round(rb / eb, 2), rN=round(rn, 4), rB=round(rb, 4))
            J[case] = dict(word=V.word(z), skies={"%s %s %s" % k: round(float(np.mean(v)), 4) for k, v in S.items()}, **z); print("  %-26s %-16s" % (case, J[case]["word"]), "   ".join("%s zN %+.2f zB %+.2f" % (f, z[f]["zN"], z[f]["zB"]) for f in X.FOOTS), flush=True)
    json.dump(J, open(os.path.join(X.HERE, "wbm2_after.json"), "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]))

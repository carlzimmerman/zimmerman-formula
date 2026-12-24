#!/usr/bin/env python3
"""WBM3, for the picture: middle speed in each bin of pull, real pairs beside 32 skies with measured orbit shapes and sizes (Newton, the law).
  python3 -B profile_wbm3.py OUT NPROC    -> wbm3_profile.json     No word rests on it. Information only; kappa = 1/2 FITTED."""
import sys; sys.dont_write_bytecode = True
import json, os
import multiprocessing as mp
import numpy as np
import wbm3 as T3; X = T3.install()[0]
EDGE = np.array([-1.5, -1.1, -.8, -.5, -.2, .1, .5, 1.0, 2.2])


def med(gN, vt, a0):
    b = np.digitize(np.log10(gN / a0), EDGE) - 1
    return [float(np.median(vt[b == j])) if (b == j).sum() >= 20 else None for j in range(8)], [int((b == j).sum()) for j in range(8)]


def job(x):
    s, k, g = x; at, v = X.corners("main", s, k, X.GL["J"]); o = X.made(s, k, X.alpha_of(X.GL[s]["c"]["sep_kAU"], v, at), g, size="measured")
    return {f: med(o["gN"], o["vt"], X.H.FOOT[f])[0] for f in X.FOOTS}


def average(rows):
    return [None if any(r[j] is None for r in rows) else round(float(np.mean([r[j] for r in rows])), 4) for j in range(8)]


def rounded(v):
    return [None if q is None else round(q, 4) for q in v]


def main(out, nproc):
    Z = X.setup(out, ("U", "R")); X.GL["J"] = json.load(open(os.path.join(X.HERE, "wbm2_shapes.json")))
    jobs = [(s, k, g) for s in "UR" for g in X.GRAV for k in range(32)]; J = {}
    with mp.get_context("fork").Pool(nproc) as P:
        r = P.map(job, jobs, chunksize=1)
    for s in "UR":
        c = {k: Z["%s_main|%s" % (s, k)] for k in X.W.COLS}; gN, vt = X.W.arr(c); rng = np.random.default_rng(1)
        for f in X.FOOTS:
            a0 = X.H.FOOT[f]; m, n = med(gN, vt, a0); bs = [med(gN[i], vt[i], a0)[0] for i in (rng.integers(0, len(vt), len(vt)) for _ in range(300))]
            e = [None if m[j] is None else float(np.std([b[j] for b in bs if b[j] is not None])) for j in range(8)]
            sky = {g: average([y[f] for (t, k, h), y in zip(jobs, r) if t == s and h == g]) for g in ("N", "B_" + f)}
            J["%s %s" % (s, f)] = dict(edges=EDGE.tolist(), n=n, real=rounded(m), err=rounded(e), newton=sky["N"], law=sky["B_" + f]); print(s, f, J["%s %s" % (s, f)])
    json.dump(J, open(os.path.join(T3.HERE, "wbm3_profile.json"), "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]))

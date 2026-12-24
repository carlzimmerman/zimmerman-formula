#!/usr/bin/env python3
"""WBM2, afterwards, no vote: what if Gaia's errors of motion are 1.2 times the quoted ones (blind repeat: 1.21 near, 0.81 far)?
Larger errors blur the directions of the slow, widest pairs most, which could pass for rounder orbits there. Templates, shapes and skies again.
  python3 -B noise_wbm2.py OUT NPROC [factor]    -> wbm2_noise.json        Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import json, os
import multiprocessing as mp
import numpy as np
import wbm2 as X
import read_wbm2 as V

NT = 16


def main(out, nproc, fac):
    al = ("U", "R", "cU", "cR"); Z = X.setup(out, al)
    for s in al:                                                         # the true noise is larger; the errors used in the cuts stay the quoted ones
        X.GL[s]["L1"], X.GL[s]["L2"] = X.GL[s]["L1"] * fac, X.GL[s]["L2"] * fac
    jobs = [(s, i, k) for k in range(NT) for i in range(0, len(X.TAL), 2) for s in ("R", "U", "cU", "cR")]; grid = X.TAL[::2]
    with mp.get_context("fork").Pool(nproc) as P:
        r = P.map(X.tjob, jobs, chunksize=1)
    T = {s: np.array([np.mean([q for x, i, q in r if x == s and i == 2 * j], 0) for j in range(len(grid))]) for s in al}
    T = {s: np.array([np.interp(X.TAL, grid, T[s][:, b]) for b in range(T[s].shape[1])]).T.tolist() for s in al}
    Q = json.load(open(os.path.join(X.HERE, "wbm2_shapes.json")))["q"]; J = dict(factor=fac)
    for nm, use in (("all", al), ("U+cU", ("U", "cU")), ("R+cR", ("R", "cR"))):
        v, C, c2, nb = X.fit_shapes(Q, T, use); J[nm] = dict(corners=v.tolist(), cov=C.tolist(), chi2=c2, bins=nb); print("%-5s corners %s +- %s  chi2 %.1f for %d bins" % (nm, v.round(2), np.sqrt(np.diag(C)).round(2), c2, nb), flush=True)
    X.GL["J"] = J; jobs = [("main", s, k, g) for k in range(X.NSKY) for g in X.GRAV for s in "RU"]; S, z = {}, {}
    with mp.get_context("fork").Pool(nproc) as P:
        r = P.map(X.sjob, jobs, chunksize=1)
    for (_, s, k, g), x in zip(jobs, r):
        for f in x["g"]:
            S.setdefault((s, g[0], f), []).append(x["g"][f][0])
    G = {}
    for s in "UR":
        c = {k: Z["%s_main|%s" % (s, k)] for k in X.W.COLS}; G[s] = X.gammas(*X.W.arr(c), 32)
    for f in X.FOOTS:
        g = {s: G[s][f][0] for s in "UR"}; a = [V.joint(g, {s: np.array(S[s, h, f]) for s in "UR"}, f, "UR") for h in "NB"]; z[f] = dict(zN=round(a[0][0] / a[0][1], 2), zB=round(a[1][0] / a[1][1], 2))
    J["skies"] = {"%s %s %s" % k: round(float(np.mean(v)), 4) for k, v in S.items()}; J["z"] = z; J["word"] = V.word(z); print(J["skies"]); print(J["word"], z)
    json.dump(J, open(os.path.join(X.HERE, "wbm2_noise.json"), "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), float(sys.argv[3]) if len(sys.argv) > 3 else 1.2)

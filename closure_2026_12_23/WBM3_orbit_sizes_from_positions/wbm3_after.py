#!/usr/bin/env python3
"""WBM3, afterwards, no vote: hidden stars also blur the directions. So for each kind of hidden star the orbit shapes are read again from the
directions with that kind in the made-up pairs, and the skies are made with those shapes and the measured orbit sizes: everything consistent.
  python3 -B wbm3_after.py OUT NPROC    -> wbm3_after.json        Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import json, os
import multiprocessing as mp
import numpy as np
import wbm3 as T3
X, V, LAW = T3.install()
KINDS = {"hidden 0.179": {}, "no hidden stars": dict(f=0.0), "hidden 0.373": dict(f=.373), "slow ones only": dict(slow=True)}; NT = 16; AL4 = ("U", "R", "cU", "cR")


def tjob(x):
    kind, s, i, k = x; o = X.made(s, 5000 + k, X.TAL[i], size="measured", **KINDS[kind]); return [m[0] for m in X.means(o["sk"], o["q"], s[0] == "c")]


def main(out, nproc):
    X.CASES.update({k: dict(size="measured", **v) for k, v in KINDS.items()}); Z = X.setup(out, AL4); Q = json.load(open(os.path.join(T3.W2, "wbm2_shapes.json")))["q"]; G, J = {}, {}
    for s in "UR":
        G[s] = X.gammas(*X.W.arr({k: Z["%s_main|%s" % (s, k)] for k in X.W.COLS}), 32)
    for kind in KINDS:
        jobs = [(kind, s, i, k) for k in range(NT) for i in range(0, 13, 2) for s in ("R", "U", "cU", "cR")]
        with mp.get_context("fork").Pool(nproc) as P:
            r = P.map(tjob, jobs, chunksize=1)
        grid = X.TAL[::2]; T = {}
        for s in AL4:
            m = np.array([np.mean([q for (_, t, i, k), q in zip(jobs, r) if t == s and i == 2 * j], 0) for j in range(len(grid))]); T[s] = np.array([np.interp(X.TAL, grid, m[:, b]) for b in range(m.shape[1])]).T.tolist()
        v, C, c2, nb = X.fit_shapes(Q, T, AL4); X.GL["J"] = {"all": dict(corners=v.tolist(), cov=C.tolist())}; jobs = [(kind, s, k, g) for k in range(X.NSKY) for g in X.GRAV for s in "RU"]; S, z = {}, {}
        with mp.get_context("fork").Pool(nproc) as P:
            r = P.map(X.sjob, jobs, chunksize=1)
        for (_, s, k, g), y in zip(jobs, r):
            for f in y["g"]:
                S.setdefault((s, g[0], f), []).append(y["g"][f][0])
        for ss, tag in (("UR", ""), ("U", " near"), ("R", " far")):
            for f in X.FOOTS:
                g = {s: G[s][f][0] for s in ss}; q = [V.joint(g, {s: np.array(S[s, h, f]) for s in ss}, f, ss) for h in "NB"]; z[f + tag] = dict(zN=round(q[0][0] / q[0][1], 2), zB=round(q[1][0] / q[1][1], 2))
        J[kind] = dict(corners=v.round(3).tolist(), err=np.sqrt(np.diag(C)).round(3).tolist(), chi2=round(c2, 1), bins=nb, word=V.word({f: z[f] for f in X.FOOTS}), z=z, skies={"%s %s %s" % k: round(float(np.mean(v)), 4) for k, v in S.items()})
        print("%-16s shapes %s chi2 %.1f / %d   %-15s %s" % (kind, v.round(2), c2, nb, J[kind]["word"], "  ".join("%s %+.2f %+.2f" % (k, q["zN"], q["zB"]) for k, q in z.items())), flush=True)
    json.dump(J, open(os.path.join(T3.HERE, "wbm3_after.json"), "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]))

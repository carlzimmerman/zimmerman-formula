#!/usr/bin/env python3
"""SHD1, after both counts: the window's best is its slow edge, 3.5 Gyr, but the made-up samples had 2 (rows 1.5). What would the gap to Simba be if 3.5 were true? Changes no word.
  python3 -B shd1_edge.py ROW...     Information only. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import sys, json; sys.dont_write_bytecode = True
import shd1 as S, numpy as np
R = {}
for row in sys.argv[1:]:
    lab, t, st, M, xs = S.load(row); xs = xs[-1:]; x = xs[0]; taus = [q for q in S.grid(row)]; W = S.window(taus); b = M["canonical", x, 0.0]; T, V = b.st.data(t["v"] - b.f0)
    for ft in S.FTS:
        gap = lambda T, V: min(M[ft, x, q].fit(T, V)["C"] for q in W) - M[ft, x, S.INF].fit(T, V)["C"]; o = {}
        for a, (nm, tau) in enumerate((("3.5 true", 3.5), ("Simba true", S.INF))):
            g = []
            for i in range(60): v, eps = M[ft, x, tau].fake(np.random.default_rng([77, a, i])); q = st.data(v - b.f0); g.append(gap(q[0] + eps, q[1]))
            o[nm] = np.array(g)
        m = gap(T, V); R[f"{row} {ft}"] = dict(measured=m, **{k: np.percentile(v, [2.5, 50, 97.5]).tolist() for k, v in o.items()})
        S.say(f"{row:5s} [{ft:9s}] window less Simba: measured {m:+.1f} | 3.5 Gyr true: {' '.join('%+.0f' % v for v in R[f'{row} {ft}']['3.5 true'])}, as high as measured in {(o['3.5 true'] >= m).sum()} of 60 | Simba true: {' '.join('%+.0f' % v for v in R[f'{row} {ft}']['Simba true'])}, as low as measured in {(o['Simba true'] <= m).sum()} of 60")
json.dump(R, open(S.os.path.join(S.HERE, "cache", "edge_" + "_".join(sys.argv[1:]) + ".json"), "w")); open(S.os.path.join(S.HERE, "cache", "edge_" + "_".join(sys.argv[1:]) + ".txt"), "w").write("\n".join(S.OUT) + "\n")

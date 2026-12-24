#!/usr/bin/env python3
"""WBM13, afterwards, no vote: with the double-looking pairs out and hidden stars by colour in the skies (`main`), what do the strong pairs' speeds still follow?
slopes: middle line of ln speed on ln error of motion, ln distance, ln separation, ln mass, shared redness t (mag at MG 6), one level per list; real minus the mean over 48 skies, error = scatter over the skies.
who: speed over sky of the partners of the weak pairs, of all strong pairs and of the weak pairs.
python3 -B wbm13_after.py slopes LIST(U|R|N|all) CUT     |  who FOOT CUT"""
import sys
from wbm13_known import *
P = props(); K = keep(sys.argv[3])


def med(X, y, n=40):
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    for _ in range(n):
        w = 1 / np.maximum(abs(y - X @ b), .02); c = np.linalg.solve((X.T * w) @ X, (X.T * w) @ y); d = np.max(abs(c - b)); b = c
        if d < 1e-5: break
    return b


if sys.argv[1] == "slopes":
    from wbm13_model import Model, stars, track, TG, EXT, HERE
    ls = ZA if sys.argv[2] == "all" else (sys.argv[2],); tr = track(); S = np.load(os.path.join(EXT, "wbm11/stars.npz")); q = Model(os.path.join(HERE, "wbm13_model_1.npz")); X, Y, V = [], [], []
    for i, z in enumerate(ls):
        o = stars(z, S, tr); k = np.flatnonzero(K[z] & (P[z]["gN"] > 4 * A0["canonical"]) & (o["M"].min(1) > 4)); t = q.post(o, k) @ TG; p = cut(P[z], k); L = lambda a: np.log(p[a]) - np.log(p[a]).mean(); lev = np.zeros((len(k), len(ls))); lev[:, i] = 1; X.append(np.column_stack([p["lnerr"] - p["lnerr"].mean(), L("dist"), L("sep"), L("M"), t - t.mean(), lev])); Y.append(np.log(real(z)[k])); V.append(np.log(np.maximum(sky("main", z, "N", 48)[:, k], 1e-4)))
    X, Y, V = np.concatenate(X), np.concatenate(Y), np.concatenate(V, 1); b = med(X, Y); B = np.array([med(X, v) for v in V]); print("%-4s %-6s %5d pairs  " % (sys.argv[2], sys.argv[3], len(Y)), "  ".join("%s %+.3f +- %.3f (skies %+.3f)" % (n, b[i] - B[:, i].mean(), B[:, i].std(ddof=1), B[:, i].mean()) for i, n in enumerate(("error", "distance", "separation", "mass", "shared redness"))), " level", (b[5:] - B[:, 5:].mean(0)).round(3))
else:
    f = sys.argv[2]
    for z in ZA:
        p = cut(P[z], K[z]); s = sets(p, z, f); v = np.log(real(z)[K[z]]); m = np.log(np.maximum(sky("main", z, "N")[:, K[z]], 1e-4)); b = np.log(np.maximum(sky("main", z, "B_" + f)[:, K[z]], 1e-4)); part = s["b"][s["w3"] > 0]
        g = lambda i, w=None: (np.median(v[i]) - np.median(m[:, i], 1).mean(), np.median(m[:, i], 1).std(ddof=1)) if w is None else (wmid(v[i][None], w)[0] - wmid(m[:, i], w).mean(), wmid(m[:, i], w).std(ddof=1)); print("%-9s %-4s %s  ln speed over Newton's skies: weak pairs %+.3f +- %.3f (the law asks %+.3f) | their partners %+.3f +- %.3f | all strong %+.3f +- %.3f | strong pairs that are nobody's partner %+.3f +- %.3f" % (f, sys.argv[3], z, *g(s["all"]), np.median(b[:, s["all"]], 1).mean() - np.median(m[:, s["all"]], 1).mean(), *g(s["b"], s["w3"]), *g(s["b"]), *g(np.setdiff1d(s["b"], part))))

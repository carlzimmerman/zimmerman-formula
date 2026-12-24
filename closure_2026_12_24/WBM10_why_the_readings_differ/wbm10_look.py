#!/usr/bin/env python3
"""WBM10, after the reading, no vote: what the slow kind looks like.  python3 -B wbm10_look.py FOOT
 1. the whole contrast at the nine deciles of the speeds (a shift of all, or only of the fast end?)
 2. the middle of r against how much a pair looks like a weak one (score of a flexible classifier, trained on odd pairs, used on even ones and the other way round)
 3. what the pairs that look most like weak ones are"""
from wbm10_read import *
from sklearn.ensemble import HistGradientBoostingClassifier as HG
f = sys.argv[1]; X = Foot(f); D = Data(); sd = X.sd(); V = {l: D.real(l, "all") for l in L9.SAM}; Q9 = np.arange(1, 10) / 10; KS = ("MGb", "MGf", "xb", "xf", "dist", "lnerr", "ruwe")


def wq(v, w):
    o = np.argsort(v); c = np.cumsum(w[o]); return np.interp(Q9 * c[-1], c - w[o] / 2, v[o])


print(f, "1. minus (near - mix) at the deciles of r, in shares; three pools by their sky errors"); g = np.random.default_rng(4)
for z in "RU":
    q = np.array([1 / sd[z, p, "whole"] ** 2 for p in POOLS]); q = q / q.sum(); real, sky = 0, 0
    for i, p in enumerate(POOLS):
        s = X.S[z, p]; l = s["list"]; h = lambda v: -(wq(D.r(l, v)[s["b"]], s["near"]) - wq(D.r(l, v)[s["b"]], s["mix"])) / X.d[z]
        real = real + q[i] * h(V[l]); sky = sky + q[i] * np.array([h(v) for v in D.sky("main", l, "N")[:100]])
    print("  ", dict(R="far ", U="near")[z], "contrast", np.round(real - sky.mean(0), 2), "error", np.round(sky.std(0, ddof=1), 2))
print("2. middle of r (minus the zone's mix) by fifths of likeness to the weak pairs, then the weak pairs' own spread over the fifths")
for z in "RU":
    p = D.P[z]; F = lambda q, k: np.stack([q[n][k] for n in KS], 1); s = X.S[z, "strong"]; a, b = s["a"], s["b"]; A, y = np.concatenate([F(p, a), F(p, b)]), np.r_[np.ones(len(a)), np.zeros(len(b))]; h = np.arange(len(y)) % 2; M = []
    for t in (0, 1):
        M.append(HG(max_iter=120, learning_rate=.06, max_leaf_nodes=12, min_samples_leaf=60, l2_regularization=5., random_state=t).fit(A[h == t], y[h == t]))
    sc = np.where(h == 0, M[1].decision_function(A), M[0].decision_function(A)); cut = np.quantile(sc[y == 0], [.2, .4, .6, .8]); W5 = np.bincount(np.digitize(sc[y == 1], cut), minlength=5) / len(a); allr = 0
    print("  ", dict(R="far ", U="near")[z], "weak pairs in the fifths of the strong ones:", W5.round(2)); num, den = np.zeros(5), np.zeros(5)
    for pl in POOLS:
        s = X.S[z, pl]; l = s["list"]; B = F(D.P[l], s["b"]); c = sc[y == 0] if pl == "strong" else (M[0].decision_function(B) + M[1].decision_function(B)) / 2; r = D.r(l, V[l])[s["b"]]; r = r - wmed(r, s["mix"]); i = np.digitize(c, cut); m = np.array([np.median(r[i == k]) for k in range(5)]); n = np.bincount(i, minlength=5); e = 1.25 * .64 / np.sqrt(n)
        print("      %-7s" % pl, " ".join("%+.3f+-%.3f" % x for x in zip(m, e)), "pairs", n); num += m / e ** 2; den += 1 / e ** 2
    print("      %-7s" % "all", " ".join("%+.3f+-%.3f" % x for x in zip(num / den, den ** -.5)))
    top = np.flatnonzero(y == 0)[sc[y == 0] > cut[3]] - len(a); bs = X.S[z, "strong"]["b"]; print("      3. strong pairs, all / fifth most like weak ones / weak pairs: " + "; ".join("%s %.2f / %.2f / %.2f" % (k, np.median(p[k][bs]), np.median(p[k][bs][top]), np.median(p[k][a])) for k in KS))

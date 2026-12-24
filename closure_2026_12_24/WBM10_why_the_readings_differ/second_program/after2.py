"""looks made AFTER the real reading; no vote. Why does the smoother predict so much less than the weighted middles? Can KIND come from the method?"""
from lib2 import *
import pickle, time
from scipy.linalg import solve_triangular, cholesky
t0 = time.time(); R = Read(); MM = pickle.load(open(os.path.join(OUT, "middles.pkl"), "rb")); RM = pickle.load(open(os.path.join(OUT, "real_middles.pkl"), "rb"))
N, K = R.logs("main", "N"), R.logs("known", "N"); V = {s: np.log(R.L.real(s, "all"))[None] for s in L9.SAM}; srt = {s: np.sort(N[s], 0) for s in L9.SAM}
uof = lambda s, X: np.stack([(np.searchsorted(srt[s][:, i], X[:, i], "left") + np.searchsorted(srt[s][:, i], X[:, i], "right")) / 512 for i in range(X.shape[1])], 1) / .513
U = {s: uof(s, np.concatenate([V[s], K[s], N[s]])) for s in L9.SAM}; rng = np.random.default_rng(3); WD = {f: weights(MM["N"], MM["B_" + f], RM["boot"], f) for f in FOOTS}
def say(tag, f, val):
    """val[z] = array over (real, 64 known, 256 main) of a contrast in ln speed."""
    w, D = WD[f]; o = []
    for nm, zs in (("near", "U"), ("far", "R"), ("together", "UR")):
        x = -sum(w[z] * val[z] for z in zs) / sum(w[z] * D[z] for z in zs); o.append("%s %+.3f +- %.3f" % (nm, x[0] - x[65:].mean(), max(x[1:65].std(ddof=1), x[65:].std(ddof=1))))
    print("  %-9s %-58s %s" % (f, tag, "  ".join(o)), flush=True)
print("A. the same weights, but the mean of u in place of the middle (errors: skies only, no resampling)")
for f in FOOTS:
    for a in POOLS:
        val = {}
        for z in "UR":
            g = R.S[z, f][a]; val[z] = U["c" + z if a == "close" else z][:, g["i"]] @ (g["near"] - g["mix"])
        say("direct, " + a, f, val)
print("B. smoothers of fixed width and stiffness: predicted for the strong pairs; what they leave over in their own training pools (near minus mix)")
for f in FOOTS:
    for tr in (("mid", "close"), ("mid",), ("close",)):
        for wd, rd in ((16., 1.), (4., 100.), (4., 10.), (2., 30.), (2., 3.)):
            pr, le = {}, {}
            for z in "UR":
                G = R.S[z, f]; sm = lambda a: "c" + z if a == "close" else z; X = np.concatenate([feat(R.P[sm(a)], G[a]["i"], z) for a in tr]); Y = np.concatenate([U[sm(a)][:, G[a]["i"]] for a in tr], 1).T; pool = np.concatenate([np.full(len(G[a]["i"]), j) for j, a in enumerate(tr)]); Xs = feat(R.P[z], G["strong"]["i"], z)
                C = X[rng.choice(len(X), 1200, replace=False)]; k = lambda a: np.exp(-np.maximum((a ** 2).sum(1)[:, None] + (C ** 2).sum(1) - 2 * a @ C.T, 0) / 2 / wd ** 2); Lc = cholesky(k(C) + 1e-6 * np.eye(1200), lower=True); F = solve_triangular(Lc, k(X).T, lower=True).T; Fs = solve_triangular(Lc, k(Xs).T, lower=True).T
                for j in range(len(tr)):
                    q = pool == j; F[q] -= F[q].mean(0); Y[q] -= Y[q].mean(0)
                b = np.linalg.solve(F.T @ F + rd * np.eye(1200), F.T @ Y); g = G["strong"]; pr[z] = ((g["near"] - g["mix"]) @ Fs) @ b; r = Y - F @ b
                v = [1 / contrasts(MM["N"], f)[z, a, "whole"].var() for a in tr]; le[z] = sum(v[j] * ((G[a]["near"] - G[a]["mix"]) @ r[pool == j]) for j, a in enumerate(tr)) / sum(v)
            say("train %s width %g stiffness %g: predicted" % ("+".join(tr), wd, rd), f, pr); say("      left over in training pools", f, le)
print("time %.0f" % (time.time() - t0)); print("C. the whole contrast with 1, 3, 10, 30, 100, 300 nearest (not balanced), each pool; middles"); X3 = {s: np.concatenate([V[s], K[s], N[s]]) - R.m["main", s] for s in L9.SAM}
for f in FOOTS:
    for a in POOLS:
        for k in (1, 3, 10, 30, 100, 300):
            val = {}
            for z in "UR":
                g = R.S[z, f][a]; s = "c" + z if a == "close" else z; d, j = cKDTree(feat(R.P[s], g["i"], z)).query(feat(R.P[z], R.S[z, f]["weak"]["i"], z), k=[*range(1, k + 1)]); q = np.bincount(j.ravel(), minlength=len(g["i"])).astype(float); q /= q.sum(); m = q > 0; val[z] = wmid(X3[s][:, g["i"][m]], q[m]) - wmid(X3[s][:, g["i"]], g["mix"])
            say("%s, %d nearest" % (a, k), f, val)
print("D. the whole contrast at other places of the speed distribution (a wrong mass shifts all alike)")
def wq(X, w, t):
    o = np.argsort(X, 1); c = np.cumsum(w[o], 1); j = (c < t * c[:, -1:]).sum(1); return np.take_along_axis(np.take_along_axis(X, o, 1), np.clip(j, 0, X.shape[1] - 1)[:, None], 1)[:, 0]
for f in FOOTS:
    for t in (.1, .25, .4, .5, .6, .75, .9):
        for tg, ps in (("strong", ("strong",)), ("others", ("mid", "close"))):
            val = {}
            for z in "UR":
                v, x = [], []
                for a in ps:
                    g = R.S[z, f][a]; s = "c" + z if a == "close" else z; y = X3[s][:, g["i"]]; c = wq(y, g["near"], t) - wq(y, g["mix"], t); x.append(c); v.append(1 / c[65:].var())
                val[z] = sum(p * q for p, q in zip(v, x)) / sum(v)
            say("%s, place %.2f" % (tg, t), f, val)
print("time %.0f" % (time.time() - t0)); print("E. 150 made-up target kinds (blobs 1.5 spreads wide round a random strong pair, as many as the weak ones): do strong and other pairs agree in the real sky?")
f = "canonical"
for z in "UR":
    G = R.S[z, f]; p = R.P[z]; i = G["strong"]["i"]; Q = np.stack([(p[k][i] - p[k][i].mean()) / p[k][i].std() for k in PROP], 1); Fz = {a: (cKDTree(feat(R.P["c" + z if a == "close" else z], G[a]["i"], z)), U["c" + z if a == "close" else z][:, G[a]["i"]], G[a]["mix"]) for a in POOLS}; o = {a: [] for a in POOLS}; Xs = feat(p, i, z)
    for c in rng.choice(len(i), 150, replace=False):
        w = np.exp(-.5 * ((Q - Q[c]) ** 2).sum(1) / 1.5 ** 2); q = rng.choice(len(i), len(G["weak"]["i"]), p=w / w.sum())
        for a, (T, u, mx) in Fz.items():
            if a == "strong":
                h = np.bincount(q, minlength=len(i)) / len(q)
            else:
                j = T.query(Xs[q], k=3)[1]; h = np.bincount(j.ravel(), minlength=len(mx)) / j.size
            o[a].append(u @ (h - mx))
    o = {a: np.array(x) - np.array(x)[:, 65:].mean(1)[:, None] for a, x in o.items()}; v = {a: 1 / o[a][:, 65:].var() for a in ("mid", "close")}; I = (v["mid"] * o["mid"] + v["close"] * o["close"]) / sum(v.values()); T = o["strong"]; cc = lambda a, b: np.array([np.corrcoef(a[:, s], b[:, s])[0, 1] for s in range(a.shape[1])]); r = cc(T, I); sl = (T * I).mean(0) / (T * T).mean(0); D = WD[f][1][z]
    print("  %s correlation real %+.2f, skies %+.2f +- %.2f; I on T slope real %.2f; size of T over kinds, in the boost: real %.3f skies %.3f; of I: real %.3f skies %.3f; mid-close correlation real %+.2f skies %+.2f +- %.2f" % ({"U": "near", "R": "far"}[z], r[0], r[1:].mean(), r[1:].std(), sl[0], T[:, 0].std() / D, T[:, 1:].std() / D, I[:, 0].std() / D, I[:, 1:].std() / D, cc(o["mid"], o["close"])[0], cc(o["mid"], o["close"])[1:].mean(), cc(o["mid"], o["close"])[1:].std()))
print("F. levels: middle r of all pairs of a pool under its mix, real minus skies, in ln speed")
for f in FOOTS:
    print("  ", f, {"%s %s" % (z, a): round(float(RM["real"][z, f, a, "mix"][0] - MM["N"][z, f, a, "mix"].mean()), 4) for z in "UR" for a in POOLS})
print("time %.0f" % (time.time() - t0))

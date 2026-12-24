"""the other way (WAYS.md): learn u from middle and close pairs, predict the strong pairs' contrast 'near minus mix'.
  ways2.py          skies only (one known sky stands for the real one)
  ways2.py real     with the real speeds"""
from lib2 import *
import pickle, time
from scipy.linalg import cho_factor, cho_solve, solve_triangular, cholesky
real = len(sys.argv) > 1 and sys.argv[1] == "real"; t0 = time.time(); R = Read(); MM = pickle.load(open(os.path.join(OUT, "middles.pkl"), "rb"))
N, K = R.logs("main", "N"), R.logs("known", "N"); srt = {s: np.sort(N[s], 0) for s in L9.SAM}
def uof(s, X):
    return np.stack([(np.searchsorted(srt[s][:, i], X[:, i], "left") + np.searchsorted(srt[s][:, i], X[:, i], "right")) / 512 for i in range(X.shape[1])], 1)
V = {s: np.log(R.L.real(s, "all"))[None] if real else K[s][:1] for s in L9.SAM}
U0 = {s: uof(s, np.concatenate([V[s], K[s], N[s]])) for s in L9.SAM}; UP, DN = ({s: uof(s, K[s] + h).mean(1) for s in L9.SAM} for h in (.05, -.05))
WID, RID = (2., 4., 8., 16.), 10. ** np.arange(-1, 8); rng = np.random.default_rng(5); RES = {}
bt = R.middles({s: x[:1] for s, x in K.items()}, boot=300); print("time %.0f" % (time.time() - t0), flush=True)
for f in FOOTS:
    w, D = weights(MM["N"], MM["B_" + f], bt, f)
    for z in "UR":
        G = R.S[z, f]; p, c = R.P[z], R.P["c" + z]; mi, st, wk = G["mid"]["i"], G["strong"]["i"], G["weak"]["i"]; X = np.concatenate([feat(p, mi, z), feat(c, G["close"]["i"], z)]); Xs = feat(p, st, z); pool = np.r_[np.zeros(len(mi), int), np.ones(len(c["M"]), int)]
        q = lambda s: np.exp(-.5 * sum(((R.P[s][k] - np.median(p[k][wk])) / p[k][wk].std()) ** 2 for k in PROP) / 1.5 ** 2); bz, bc = q(z), q("c" + z)
        dc = G["strong"]["near"] - G["strong"]["mix"]; amp = .4 * D[z] / (dc @ bz[st])                        # planted in ln speed: opens 0.4 of the boost in the strong pairs (weighted mean)
        A = uof(z, K[z] - amp * bz); B = uof("c" + z, K["c" + z] - amp * bc); u1 = np.concatenate([U0[z], A]); u2 = np.concatenate([U0["c" + z], B])
        Y = np.concatenate([u1[:, mi], u2], 1).T; Ys = u1[:, st].T; sl = lambda s: (UP[s].mean() - DN[s].mean()) / .1; slope = {"s": sl(z), "c": sl("c" + z)}     # u per ln speed
        Y = np.where(pool[:, None] == 0, Y / slope["s"], Y / slope["c"]); Ys = Ys / slope["s"]; ns = Y.shape[1]
        C = X[rng.choice(len(X), 1200, replace=False)]; fold = rng.integers(0, 5, len(X)); cv = np.zeros((len(WID), len(RID), ns)); P = np.zeros((len(WID), len(RID), ns)); null = np.zeros(ns)
        sq = lambda a: np.maximum((a ** 2).sum(1)[:, None] + (C ** 2).sum(1) - 2 * a @ C.T, 0)
        d2, ds, dC = sq(X), sq(Xs), sq(C)
        def fit(F, y, g):
            m = np.zeros((2, F.shape[1])); h = np.zeros((2, y.shape[1])); F, y = F.copy(), y.copy()
            for a in (0, 1):
                k = g == a; m[a], h[a] = F[k].mean(0), y[k].mean(0); F[k] -= m[a]; y[k] -= h[a]
            e, Q = np.linalg.eigh(F.T @ F); return m, h, np.maximum(e, 0), Q, Q.T @ (F.T @ y)
        for a, wd in enumerate(WID):
            k = lambda d: np.exp(-d / 2 / wd ** 2); Lc = cholesky(k(dC) + 1e-6 * np.eye(len(C)), lower=True); F = solve_triangular(Lc, k(d2).T, lower=True).T; Fs = solve_triangular(Lc, k(ds).T, lower=True).T
            for v in range(5):
                o = fold == v; m, h, e, Q, b = fit(F[~o], Y[~o], pool[~o]); T = (F[o] - m[pool[o]]) @ Q; y = Y[o] - h[pool[o]]
                null += (y ** 2).sum(0) / len(WID)
                for l, r in enumerate(RID):
                    cv[a, l] += ((y - T @ (b / (e + r)[:, None])) ** 2).sum(0)
            m, h, e, Q, b = fit(F, Y, pool); T = (dc @ Fs) @ Q
            for l, r in enumerate(RID):
                P[a, l] = T @ (b / (e + r)[:, None])
        j = cv.reshape(-1, ns).argmin(0); pred = P.reshape(-1, ns)[j, np.arange(ns)]; meas = dc @ Ys; lev = np.stack([Y[pool == a].mean(0) for a in (0, 1)]); Yc = Y - lev[pool]; near = {}
        jj = cKDTree(X).query(Xs, k=300)[1]
        for k in (3, 30, 300):
            near[k] = np.stack([dc @ np.take(Yc[:, i], jj[:, :k]).mean(1) for i in range(ns)])
        gain = 1 - cv.reshape(-1, ns).min(0) / null; RES[z, f] = dict(pred=pred, meas=meas, near=near, j=j, w=w[z], D=D[z], gain=gain)
        print("%s %s slope of u %.3f %.3f amp %.3f chosen (width, stiffness) %s gain in squared error %.5f; skies: %s  time %.0f" % (z, f, slope["s"], slope["c"], amp, (WID[j[0] // 9], RID[j[0] % 9]), gain[0], np.bincount(j[1:321], minlength=36).reshape(4, 9).tolist(), time.time() - t0), flush=True)
pickle.dump(RES, open(os.path.join(OUT, "ways_real.pkl" if real else "ways_sky.pkl"), "wb"))
print("\nin shares of the boost (minus contrast / law's effect). place 0 = %s" % ("REAL" if real else "a known sky")); kn, mn, pl = slice(1, 65), slice(65, 321), slice(321, 385)
for f in FOOTS:
    for tag, zs in (("near", "U"), ("far", "R"), ("together", "UR")):
        W_ = sum(RES[z, f]["w"] for z in zs); DD = sum(RES[z, f]["w"] * RES[z, f]["D"] for z in zs) / W_; J = lambda g: -sum(RES[z, f]["w"] * g(RES[z, f]) for z in zs) / W_ / DD
        me = J(lambda r: r["meas"])
        for nm, g in [("smoother", lambda r: r["pred"])] + [("%d nearest" % k, lambda r, k=k: r["near"][k]) for k in (3, 30, 300)]:
            x = J(g) ; e = max(x[k].std(ddof=1) for k in (mn, kn, pl)); em = max(me[mn].std(ddof=1), me[kn].std(ddof=1)); d = x - me; ed = max(d[k].std(ddof=1) for k in (mn, kn, pl)); back = (x[pl] - x[kn]).mean() / (me[pl] - me[kn]).mean(); s = x[0] - x[mn].mean(); m = me[0] - me[mn].mean(); n1 = x / back - me
            en = max(n1[k].std(ddof=1) for k in (mn, kn, pl))
            print("%-9s %-8s %-11s predicted %+.3f +- %.3f  measured (in u) %+.3f +- %.3f  difference %.1f errors | given back %.2f, so %+.3f +- %.3f, difference %.1f errors | planted: predicted %+.3f measured %+.3f; known mean %+.3f" % (f, tag, nm, s, e, m, em, (s - m) / ed, back, s / back, e / back, (s / back - m) / en, (x[pl] - x[kn]).mean(), (me[pl] - me[kn]).mean(), x[kn].mean()))

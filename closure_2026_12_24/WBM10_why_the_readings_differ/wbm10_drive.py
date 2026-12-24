#!/usr/bin/env python3
"""WBM10, after the reading, no vote: which property drives the slope of r with likeness to the weak pairs.  python3 -B wbm10_drive.py FOOT ZONE
 a. middle of r by fifths of one property (fifths of the weak pairs), three pools put together, with the share of weak and of strong pairs in each fifth
 b. slope of r with likeness (per unit of the score) after r is freed of a smooth curve in one property, or in all"""
from wbm10_read import *
from sklearn.ensemble import HistGradientBoostingClassifier as HG
f, z = sys.argv[1], sys.argv[2]; X = Foot(f); D = Data(); V = {l: D.real(l, "all") for l in (z, "c" + z)}; KS = ["MGb", "MGf", "xb", "xf", "dist", "lnerr", "ruwe"]
NM = dict(MGb="brightness, brighter", MGf="brightness, fainter", xb="redness, brighter", xf="redness, fainter", dist="distance", lnerr="error of motion", ruwe="image quality", mag1="app. mag. brighter", mag2="app. mag. fainter", rel="error over orbital speed", mass="ln mass", gb="height above the Galaxy's plane", dm="difference of brightness", av="dust, both stars")
import csv


def more(l):
    p = dict(D.P[l]); mu = 5 * np.log10(p["dist"] / 10); p["mag1"], p["mag2"], p["dm"] = p["MGb"] + mu, p["MGf"] + mu, p["MGf"] - p["MGb"]; p["mass"] = np.log(p["M"]); p["rel"] = p["lnerr"] + np.log(4.74047 * p["dist"] / 1e3) - np.log(29.7847 * np.sqrt(p["M"] / (p["sep"] * 1e3))); p["gb"] = abs(D.Z[l + "_main|b_gal"]); return p


P = {l: more(l) for l in V}; F = lambda q, k: np.stack([q[n][k] for n in KS], 1); s = X.S[z, "strong"]; a, b0 = s["a"], s["b"]; A, y = np.concatenate([F(P[z], a), F(P[z], b0)]), np.r_[np.ones(len(a)), np.zeros(len(b0))]; h = np.arange(len(y)) % 2
M = [HG(max_iter=120, learning_rate=.06, max_leaf_nodes=12, min_samples_leaf=60, l2_regularization=5., random_state=t).fit(A[h == t], y[h == t]) for t in (0, 1)]; sc = np.where(h == 0, M[1].decision_function(A), M[0].decision_function(A)); R, S, T, G = [], [], [], {k: [] for k in NM if k != "av"}
for i, pl in enumerate(POOLS):
    s = X.S[z, pl]; l = s["list"]; b = s["b"]; r = D.r(l, V[l])[b]; R.append(r - wmed(r, s["mix"])); S.append(sc[y == 0] if pl == "strong" else (M[0].decision_function(F(P[l], b)) + M[1].decision_function(F(P[l], b))) / 2); T.append(np.full(len(b), i))
    for k in G: G[k].append(P[l][k][b])
R, S, T = map(np.concatenate, (R, S, T)); G = {k: np.concatenate(v) for k, v in G.items()}; print(f, z, "a.")
for k in G:
    c = np.quantile(P[z][k][a], [.2, .4, .6, .8]); i = np.digitize(G[k], c); m = [np.median(R[i == j]) for j in range(5)]; e = [.8 / np.sqrt((i == j).sum()) for j in range(5)]; st = np.bincount(np.digitize(P[z][k][b0], c), minlength=5) / len(b0); lo, hi = P[z][k][a].min(), P[z][k][a].max(); print("   %-32s" % NM[k], " ".join("%+.3f(%.3f)" % x for x in zip(m, e)), " strong pairs", st.round(2), "edges", np.round(c, 2))


def lad(X_, y_, w=None, it=50):
    w = np.ones(len(y_)) if w is None else w; q = np.linalg.lstsq(X_, y_, rcond=None)[0]
    for _ in range(it): v = w / np.maximum(abs(y_ - X_ @ q), 2e-2); q = np.linalg.solve((X_ * v[:, None]).T @ X_, (X_ * v[:, None]).T @ y_)
    return q


def basis(x):
    c = np.quantile(x, [.02, .2, .4, .6, .8, .98]); x = np.clip(x, c[0], c[-1]); return np.stack([(x - c[0]) / (c[-1] - c[0])] + [np.maximum(x - t, 0) / (c[-1] - c[0]) for t in c[1:-1]], 1)


lev = np.stack([T == i for i in range(3)], 1).astype(float); x = np.clip(S, *np.quantile(S[T == 0], [.01, .99])); g = np.random.default_rng(2); print("b. slope of r with the score (sd of the score among strong pairs %.2f)" % S[T == 0].std())
for nm, ks in [("nothing", [])] + [(NM[k], [k]) for k in G] + [("the seven properties", KS), ("error over speed and redness", ["rel", "xb", "xf"])]:
    C = np.concatenate([x[:, None], lev] + [basis(G[k]) for k in ks], 1); q = lad(C, R)[0]; e = np.std([lad(C, R, g.exponential(size=len(R)), 15)[0] for _ in range(16)]); print("   freed of %-34s %+.3f +- %.3f" % (nm, q, e), flush=True)

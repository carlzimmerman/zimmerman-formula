#!/usr/bin/env python3
"""WBM10, after the reading, no vote: WHICH kind of pair is slow?  Far sample, all three pools.  'all' is balanced to the weak pairs also in 5 x 5 cells of two properties at a time: the pair of properties that takes the second part (near - all) away
is where the kind sits.  Then steps of one further property.  python3 -B wbm10_which.py FOOT ZONE"""
from wbm10_read import *
f, z = sys.argv[1], sys.argv[2]; X = Foot(f); D = Data(); sd = X.sd(); g = X.d[z]; V = {l: D.real(l, "all") for l in (z, "c" + z)}; ge = L9.ROOT; Z = D.Z


def more(l):
    p = D.P[l]; q = dict(p); mu = 5 * np.log10(p["dist"] / 10); q["app. mag. brighter"], q["app. mag. fainter"] = p["MGb"] + mu, p["MGf"] + mu; q["mag. difference"] = p["MGf"] - p["MGb"]; q["mass"] = np.log(p["M"]); q["colour excess brighter"], q["colour excess fainter"] = p["xb"], p["xf"]; q["mass ratio"] = p["wf"] / p["wb"]; return q


Q = {l: more(l) for l in (z, "c" + z)}
fit = np.polynomial.polynomial.polyvander2d
A = lambda q: fit((q["app. mag. brighter"] - 14) / 2, (q["app. mag. fainter"] - 16) / 2, [3, 3]); co = np.linalg.lstsq(A(Q[z]), Q[z]["lnerr"], rcond=None)[0]
for l in Q: Q[l]["error for its magnitude"] = Q[l]["lnerr"] - A(Q[l]) @ co
NAMES = dict(MGb="brightness, brighter", MGf="brightness, fainter", xb="colour excess, brighter", xf="colour excess, fainter", dist="distance", lnerr="error of motion", ruwe="image quality")


def ebal(G, q):
    lam = np.zeros(G.shape[1])
    for _ in range(200):
        u = G @ lam; w = q * np.exp(u - u.max()); w /= w.sum(); h = w @ G; H = (G * w[:, None]).T @ G - np.outer(h, h) + 1e-6 * np.eye(len(h)); d = np.linalg.solve(H, h); lam -= d * min(1, 2 / max(1e-9, np.abs(G @ d).max()))
        if np.max(abs(h)) < 1e-6: break
    return w


def cells(x, y, a, b, n=5):
    e = lambda v: np.digitize(v, np.quantile(v[a], np.arange(1, n) / n)); i = e(x) * n + (e(y) if y is not None else 0); return np.stack([(i[b] == k) - (i[a] == k).mean() for k in np.unique(i[a]) if (i[b] == k).sum() > 5], 1).astype(float)[:, 1:]


def second(extra):
    out = []
    for pool in POOLS:
        s = X.S[z, pool]; l = s["list"]; a, b = s["a"], s["b"]; J = lambda k: np.concatenate([Q[z][k][a], Q[l][k][b]]); ia, ib = np.arange(len(a)), len(a) + np.arange(len(b)); C = [(J(k) - J(k)[ia].mean()) / J(k)[ia].std() for k in PROP] + [t(J(k)).astype(float) for k in ("xb", "xf") for t in (lambda x: x > .1, lambda x: x < -.1, lambda x: x > .2)]
        G = np.stack([c[ib] - c[ia].mean() for c in C if c[ib].std() > 0], 1)
        if extra: G = np.concatenate([G, cells(J(extra[0]), J(extra[1]) if len(extra) > 1 else None, ia, ib, 5 if len(extra) > 1 else 10)], 1)
        w = ebal(G, np.ones(len(b))); r = D.r(l, V[l])[b]; out.append((-(wmed(r, s["near"]) - wmed(r, w)) / g, -(wmed(r, w) - wmed(r, s["mix"])) / g, 1 / float((w ** 2).sum())))
    q = np.array([1 / sd[z, p, "second"] ** 2 for p in POOLS]); o = np.array(out); return (q @ o[:, 0]) / q.sum(), (q @ o[:, 1]) / q.sum(), o


import itertools
b0 = second(()); print(f, z, "as read: second part %+.3f, first %+.3f  (strong, middle, close: %s)" % (b0[0], b0[1], np.round(b0[2][:, 0], 2)), "error about %.2f" % (1 / np.sqrt(sum(1 / sd[z, p, "second"] ** 2 for p in POOLS)) / g)); R = []
extra = ["app. mag. brighter", "app. mag. fainter", "mag. difference", "mass", "mass ratio", "error for its magnitude"]
for e in [(k,) for k in list(NAMES) + extra] + list(itertools.combinations(NAMES, 2)) + [("app. mag. brighter", "app. mag. fainter"), ("app. mag. fainter", "error for its magnitude"), ("mag. difference", "mass"), ("mass", "dist"), ("mass", "error for its magnitude"), ("ruwe", "error for its magnitude")]:
    x = second(e); R.append((x[0], x[1], x[2], e))
for x in sorted(R, key=lambda t: t[0])[:12] + sorted(R, key=lambda t: t[0])[-2:]: print("   second %+.3f  first %+.3f  each %s  pairs %s   with %s" % (x[0], x[1], np.round(x[2][:, 0], 2), x[2][:, 2].astype(int), " x ".join(NAMES.get(k, k) for k in x[3])))

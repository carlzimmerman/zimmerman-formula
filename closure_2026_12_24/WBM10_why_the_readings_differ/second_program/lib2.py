#!/usr/bin/env python3
"""WBM10, second program, shared parts. Weights, balancing, middles, contrasts and errors are written here afresh; only loaders are imported (WBM9 Lane, WBM5 props).
Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import os
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_24", "WBM9_stars_weighed_by_colour_too"))
import wbm9_lib as L9
import numpy as np
from scipy.spatial import cKDTree
OUT = os.path.join(ROOT, "_external_data", "wbm10_second"); A0 = L9.A0; FOOTS = ("canonical", "alt"); GAM = L9.GAM; SYS = L9.SYS
UNIT = dict(MGb=.3, MGf=.3, colb=.1, colf=.1, dist=None, lnerr=.15, ruwe=.1); DU = {"U": 30., "R": 50.}; PROP = tuple(UNIT)
POOLS = ("strong", "mid", "close"); SETS = ("mix", "all", "near"); CON = ("first", "second", "whole")


def feat(p, i, z):
    return np.stack([p[k][i] / (u or DU[z]) for k, u in UNIT.items()], 1)


def tails(p, i):
    return np.stack([g(p[k][i]).astype(float) for k in ("xb", "xf") for g in (lambda x: x > .1, lambda x: x < -.1, lambda x: x > .2)], 1)


def balance(C, T, q):
    """smallest tilt of q so that the weighted mean of C equals T. Newton steps on the convex dual, step halved until it falls."""
    s = C.std(0); G = (C - T) / s; lam = np.zeros(C.shape[1])
    def dual(l):
        u = G @ l + np.log(q); m = u.max(); return m + np.log(np.exp(u - m).sum())
    F = dual(lam)
    for _ in range(300):
        u = G @ lam + np.log(q); w = np.exp(u - u.max()); w /= w.sum(); g = w @ G
        if abs(g).max() < 1e-10:
            break
        H = (G * w[:, None]).T @ G - np.outer(g, g) + 1e-10 * np.eye(len(g)); d = np.linalg.solve(H, g); t = 1.
        while t > 1e-6 and not dual(lam - t * d) <= F - 1e-4 * t * (g @ d):
            t /= 2
        lam = lam - t * d; F = dual(lam)
    return w, float(abs(g).max())


def knn(A, B, k=3, cal=np.inf):
    d, j = cKDTree(B).query(A, k=k); ok = d < cal; n = ok.sum(1); w = ok / np.maximum(n, 1)[:, None]; q = np.zeros(len(B)); np.add.at(q, j.ravel(), w.ravel()); return q, d


def make_sets(P):
    """S[z, f][pool] = dict(i, mix, all, near, raw) weights over the pool's pairs; info for the balance check."""
    S, info = {}, {}
    for z in "UR":
        for f in FOOTS:
            p, c = P[z], P["c" + z]; y = p["gN"] / A0[f]; wk = np.flatnonzero(y < 1); st = np.flatnonzero(y > 4)
            base = lambda q, i, sq=0: np.column_stack([np.stack([(q[k][i] - p[k][st].mean()) / p[k][st].std() for k in PROP], 1)] + ([np.stack([((q[k][i] - p[k][st].mean()) / p[k][st].std()) ** 2 for k in PROP], 1)] if sq else []) + [tails(q, i)])
            G = {"weak": dict(i=wk)}
            for nm, q, i in (("strong", p, st), ("mid", p, np.flatnonzero((y >= 1) & (y <= 4))), ("close", c, np.arange(len(c["M"])))):
                o = np.ones(len(i)); g = dict(i=i); miss = {}
                if nm == "strong":
                    g["mix"] = o / len(i)
                else:
                    g["mix"], miss["mix"] = balance(base(q, i, 1), base(p, st, 1).mean(0), o)
                C, T = base(q, i), base(p, wk).mean(0); g["all"], miss["all"] = balance(C, T, o)
                n, d = knn(feat(p, wk, z), feat(q, i, z)); k = n > 0; w, miss["near"] = balance(C[k], T, n[k]); g["near"] = np.zeros(len(i)); g["near"][k] = w
                r, _ = knn(feat(p, wk, z), feat(q, i, z), cal=3.); g["raw"] = r / r.sum(); G[nm] = g
                info[z, f, nm] = dict(n=len(i), miss=miss, eff={s: 1 / (g[s] ** 2).sum() for s in ("mix", "all", "near", "raw")}, dist=np.median(d[:, 0]), most=n.max(), top=np.sort(g["near"])[::-1][:len(i) // 100 + 1].sum())
            S[z, f] = G
    return S, info


def wmid(X, w):
    """weighted middle of every row of X; w one vector or one row of weights for each row."""
    o = np.argsort(X, 1); v = np.take_along_axis(X, o, 1); q = w[o] if w.ndim == 1 else np.take_along_axis(w, o, 1); c = np.cumsum(q, 1); t = c - q / 2; h = c[:, -1:] / 2
    j = np.clip((t < h).sum(1), 1, X.shape[1] - 1)[:, None]; g = lambda a, i: np.take_along_axis(a, i, 1)
    a, b, ta, tb = g(v, j - 1), g(v, j), g(t, j - 1), g(t, j); return (a + (b - a) * np.clip((h - ta) / np.maximum(tb - ta, 1e-300), 0, 1))[:, 0]


class Read:
    def __init__(self):
        self.L = L9.Lane(); self.P = self.L.P; self.S, self.info = make_sets(self.P); self.m = {}
        for s in L9.SAM:
            for c in ("main", "published", "nohidden"):
                self.m[c, s] = np.log(np.median(self.L.sky(c, s, "N"), 0))

    def logs(self, case, g, shift=None, d=None):
        """ln speeds of all four samples in the skies of a case."""
        return {s: np.log(self.L.sky(case, s, g)) + (0 if shift is None else shift[s]) for s in L9.SAM}

    def middles(self, X, ref="main", boot=0, near="near", f_only=FOOTS, seed=11):
        """X[s] (skies, pairs) ln speeds, dict by sample (or by (sample, footing)). With boot: X has one row, that many resamplings."""
        M = {}; E = {}
        if boot:
            g = np.random.default_rng(seed); E = {s: g.exponential(size=(boot, len(self.P[s]["M"]))) for s in L9.SAM}
        for f in f_only:
            for z in "UR":
                G = self.S[z, f]
                for nm in ("weak",) + POOLS:
                    s = "c" + z if nm == "close" else z; i = G[nm]["i"]; v = (X[s, f] if (s, f) in X else X[s])[:, i]; r = v - self.m[ref, s][i]
                    def mid(a, w):
                        k = w > 0; a, w = a[:, k], w[k]; return wmid(np.repeat(a, boot, 0), E[s][:, i[k]] * w) if boot else wmid(a, w)
                    if nm == "weak":
                        o = np.ones(len(i)); M[z, f, "weak", "r"] = mid(r, o); M[z, f, "weak", "v"] = mid(v, o); continue
                    for q in SETS:
                        M[z, f, nm, q] = mid(r, G[nm][near if q == "near" else q])
                    if nm == "strong":
                        M[z, f, "strong", "v"] = mid(v, G[nm][near])
        return M


def contrasts(M, f):
    c = {}
    for z in "UR":
        for p in POOLS:
            a, b, n = (M[z, f, p, q] for q in SETS); c[z, p, "first"], c[z, p, "second"], c[z, p, "whole"] = b - a, n - b, n - a
    return c


def matched(M, f):
    return {z: M[z, f, "weak", "v"] - M[z, f, "strong", "v"] for z in "UR"}


def weights(MN, MB, Mb, f):
    a, b, t = matched(MN, f), matched(MB, f), matched(Mb, f); D = {z: b[z].mean() - a[z].mean() for z in "UR"}
    w = {z: 1 / (max(a[z].std(ddof=1), t[z].std(ddof=1)) ** 2 + (SYS[z][f] * D[z] / (GAM[f] - 1)) ** 2) for z in "UR"}; t = w["U"] + w["R"]; return {z: w[z] / t for z in "UR"}, D


def table(src, f, MB, others=("mid", "close"), zones="UR"):
    """src: dict N, K, boot, real of middles. Returns res[con] = T, I, mid, close with errors, in shares; and pool by zone."""
    w, D = weights(src["N"], MB, src["boot"], f); W = {z: w[z] / sum(w[q] for q in zones) for z in zones}; DD = sum(W[z] * D[z] for z in zones); C = {k: contrasts(v, f) for k, v in src.items()}; out = {}
    for c in CON:
        g = {}
        for k, x in C.items():
            v = {z: {p: 1 / C["N"][z, p, c].std(ddof=1) ** 2 for p in others} for z in zones}
            I = lambda ps: sum(W[z] * sum(v[z][p] * x[z, p, c] for p in ps) / sum(v[z][p] for p in ps) for z in zones)
            a = {"T": sum(W[z] * x[z, "strong", c] for z in zones), "I": I(others)}
            a |= {p: I((p,)) for p in others}; a["T-I"] = a["T"] - a["I"]
            if len(others) == 2:
                a["mid-close"] = a["mid"] - a["close"]
            for q, y in a.items():
                g.setdefault(q, {})[k] = -y / DD
            for z in zones:
                for p in ("strong",) + tuple(others):
                    g.setdefault((z, p), {})[k] = -x[z, p, c] / D[z]
        out[c] = {q: dict(val=float(np.mean(y["real"])), err=max(y[k].std(ddof=1) for k in ("N", "K", "boot")), by=[float(y[k].std(ddof=1)) for k in ("N", "K", "boot")], n0=float(y["N"].mean()), arr=y) for q, y in g.items()}
    return out, w, D


def word1(r):
    T, I, d = r["T"], r["I"], r["T-I"]
    if "mid-close" in r and abs(r["mid-close"]["val"]) > 2.5 * r["mid-close"]["err"]:
        return "CANNOT TELL"
    zi, zd = abs(I["val"]) / I["err"], abs(d["val"]) / d["err"]
    return "KIND" if zi >= 2 and I["val"] * T["val"] > 0 and zd <= 2 else "CHANCE" if zi < 2 and zd >= 2 else "CANNOT TELL"


def both(a, b):
    return a if a == b else "CANNOT TELL"


def pooled(M, f, err):
    """joined reading per zone: weak against all strong pairs plus the mean whole contrast of the three pools."""
    c = contrasts(M, f); o = {}; chi = {}
    for z in "UR":
        v = np.array([1 / err[z, p] ** 2 for p in POOLS]); x = np.stack([c[z, p, "whole"] for p in POOLS]); k = (v[:, None] * x).sum(0) / v.sum(); chi[z] = (v[:, None] * (x - k) ** 2).sum(0); o[z] = M[z, f, "weak", "r"] - M[z, f, "strong", "mix"] - k
    return o, chi


def reading(real, N, B, bt, f, zones="UR"):
    d = {z: B[z].mean() - N[z].mean() for z in zones}; sy = {z: SYS[z][f] * d[z] / (GAM[f] - 1) for z in zones}; e = {z: max(N[z].std(ddof=1), bt[z].std(ddof=1)) for z in zones}
    w = {z: 1 / (e[z] ** 2 + sy[z] ** 2) for z in zones}; t = sum(w.values()); J = lambda x: sum(w[z] * x[z] for z in zones) / t; D, s, b = J(d), J(sy), J(bt).std(ddof=1); r = J(real)
    eN, eB = (np.hypot(max(J(x).std(ddof=1), b), s) for x in (N, B)); return dict(A=(r - J(N).mean()) / D, err=max(eN, eB) / D, stat=max(J(N).std(ddof=1), J(B).std(ddof=1), b) / D, zN=(r - J(N).mean()) / eN, zB=(r - J(B).mean()) / eB, D=D)


def word5(z):
    a, b = [abs(z[f]["zN"]) for f in FOOTS], [abs(z[f]["zB"]) for f in FOOTS]
    for n, x, nm in ((a, b, "NEWTON"), (b, a, "THE BOOST")):
        if max(n) < 2 and min(x) >= 2:
            return ("FAVOURS " if min(x) >= 3 else "LEANS TO ") + nm
    return "CANNOT TELL"

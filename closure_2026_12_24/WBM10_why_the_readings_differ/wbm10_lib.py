#!/usr/bin/env python3
"""WBM10, shared parts (rules: FROZEN_CRITERIA.md): partner sets among strong, middle and close pairs, their contrasts, the steps from one reading to the other.
Real speeds only leave Data.real().  Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import json, os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "WBM9_stars_weighed_by_colour_too"))
import wbm9_lib as L9  # noqa: E402
M5, W, A0, FOOTS, wmed = L9.M5, L9.W, L9.A0, L9.FOOTS, L9.wmed
PROP = L9.PROP; NSKY = 256


def balance(p, a, b, q, square=False):
    """entropy balancing (as in WBM9): weights q exp(G lam) on the pairs b whose means and colour tails are those of the weak pairs a."""
    C = [(p[k] - p[k][a].mean()) / p[k][a].std() for k in PROP]
    if square:
        C = C + [C[i] * C[j] for i in range(7) for j in range(i, 7)]
    C = C + [t(p[k]).astype(float) for k in ("xb", "xf") for t in (lambda x: x > .1, lambda x: x < -.1, lambda x: x > .2)]
    C = np.stack([c for c in C if c[a].std() > 0 and c[b].std() > 0], 1); G = C[b] - C[a].mean(0); lam = np.zeros(C.shape[1])
    for _ in range(300):
        u = G @ lam; w = q * np.exp(u - u.max()); w /= w.sum(); g = w @ G; H = (G * w[:, None]).T @ G - np.outer(g, g) + 1e-9 * np.eye(len(g)); d = np.linalg.solve(H, g); lam -= d * min(1, 2 / max(1e-9, np.abs(G @ d).max()))
        if np.max(abs(g)) < 1e-8:
            break
    return w, float(np.max(abs(g)))


class Data(L9.Lane):
    """the pairs, their properties and WBM5's skies (inherits WBM9's loader); r = ln speed minus ln of the middle speed of the same pair over Newton's skies."""

    def joined(self, z, kind):
        """pairs of zone z: 'wide' = the wide list; 'close' = the close list with the weak pairs of the wide list put in front (they give the kind)."""
        if kind == "wide":
            return self.P[z], None
        p, c = self.P[z], self.P["c" + z]; return {k: np.concatenate([p[k], c[k]]) for k in PROP + ("xb", "xf", "gN", "sep", "M")}, len(p["gN"])

    def sets(self, z, f, pool):
        """weak pairs a and, among the pairs of the pool, three sets of weights: one = all alike, all = all balanced to the weak pairs, near = the 3 nearest, balanced; raw = 3 nearest as WBM5."""
        p, n0 = self.joined(z, "close" if pool == "close" else "wide"); y = p["gN"] / A0[f]; wide = np.arange(len(y)) < (n0 or len(y)); a = np.flatnonzero((y < 1) & wide)
        b = np.flatnonzero({"strong": (y > 4) & wide, "middle": (y >= 1) & (y <= 4) & wide, "close": ~wide}[pool]); A, B = M5.feats(p, a, z), M5.feats(p, b, z); d, j = cKDTree(B).query(A, k=3); q = np.bincount(j.ravel(), minlength=len(b)).astype(float)
        o = dict(a=a, b=b - (n0 or 0), one=np.ones(len(b)) / len(b), raw=q / q.sum(), found=float((d[:, 0] < 3).mean())); o["all"], e1 = balance(p, a, b, np.ones(len(b))); i = np.flatnonzero(q); w, e2 = balance(p, a, b[i], q[i]); o["near"] = np.zeros(len(b)); o["near"][i] = w; o["off"] = max(e1, e2)
        o["list"] = ("c" if pool == "close" else "") + z; o["eff"] = {k: round(1 / float((o[k] ** 2).sum())) for k in ("one", "all", "near", "raw")}; o["dpull"] = {k: round(float(o[k] @ np.log(y[b])), 3) for k in ("one", "all", "near")}; o["dsep"] = {k: round(float(o[k] @ np.log(p["sep"][b])), 3) for k in ("one", "all", "near")}; return o

    def r(self, s, v):
        return np.log(v) - self.m[s]


def med(S, r, k):
    return wmed(r[S["b"]], S[k])

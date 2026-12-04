#!/usr/bin/env python3
"""DR4PG1 second path (criteria section 8): a BINNED per-pair likelihood, written separately from the main estimator.
Each pair's 20 equal-probability bins of its own unsmoothed Newton distribution (histogram CDF of the 2,048 density skies,
conditioned below ln 6); the probability of the observed bin under the L2 shift mu_i; BHHH steps with an analytic gradient (scipy BFGS stalled
on the kinks of the histogram CDF and the observed Hessian is not negative definite; departure D1); the error from the
inverse of the outer-product information matrix.  It uses pg1_lib only for the pair configuration and the raw
histogram CDF tables (Row.CZ, Row.b, Row.cell, Row.slice); none of pg1_lib's fitting, interpolation or design functions.
POST HOC, information only.  kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import math
import numpy as np

NB = 20
EPS2 = 1e-3
W = 0.06
OFFS = (-1.0, -0.5, 0.0, 0.5, 1.0)


class Binned:
    def __init__(self, row, x0, dx, ng):
        self.row, self.x0, self.dx, self.ng = row, x0, dx, ng
        self.ln6 = math.log(6.0)
        cz = np.asarray(row.CZ, np.float64)                   # (n, ng + 1): CDF at the bin edges x0 - dx/2 + k dx
        self.edges_x = x0 - dx / 2 + dx * np.arange(ng + 1)
        k6 = int(np.floor((self.ln6 - self.edges_x[0]) / dx))
        w6 = (self.ln6 - self.edges_x[0]) / dx - k6
        self.top = cz[:, k6] * (1 - w6) + cz[:, k6 + 1] * w6
        self.cz = cz / np.maximum(self.top, 1e-12)[:, None]
        self.dens = np.diff(self.cz, axis=1) / dx            # (n, ng) piecewise-constant density
        # per-pair quantile edges q_1 .. q_19 (Newton, unshifted)
        n = cz.shape[0]
        self.q = np.empty((n, NB + 1))
        self.q[:, 0], self.q[:, NB] = -np.inf, self.ln6
        for k in range(1, NB):
            lev = k / NB
            j = np.argmax(self.cz >= lev, axis=1)
            j = np.clip(j, 1, ng)
            lo, hi = self.cz[np.arange(n), j - 1], self.cz[np.arange(n), j]
            fr = np.where(hi > lo, (lev - lo) / np.maximum(hi - lo, 1e-15), 0.5)
            self.q[:, k] = self.edges_x[j - 1] + fr * dx

    def F0(self, rows, y):
        u = (y - self.edges_x[0]) / self.dx
        j = np.clip(np.floor(u).astype(np.int64), 0, self.ng - 1)
        w = np.clip(u - j, 0, 1)
        c = self.cz[rows, j] * (1 - w) + self.cz[rows, j + 1] * w
        c = np.where(u <= 0, 0.0, np.where(u >= self.ng, 1.0, c))
        c = np.where(np.isneginf(y), 0.0, c)
        fl = np.where(np.isneginf(y), 0.0, np.clip(np.exp(np.minimum(y, self.ln6)) / 6.0, 0, 1))
        return (1 - EPS2) * np.clip(c, 0, 1) + EPS2 * fl

    def F(self, rows, y):
        """the histogram CDF box-averaged over +-W (W = 0.06, three grid bins), so that its slope is not the noisy
        per-bin histogram height (departure D1)."""
        return np.mean([self.F0(rows, y + o * W) for o in OFFS], axis=0)

    def f(self, rows, y):
        return (self.F(rows, y + W) - self.F(rows, y - W)) / (2 * W)


def second_fit(row, x, tmpl, bn):
    np.seterr(divide="ignore", invalid="ignore", over="ignore")
    ok = np.isfinite(x)
    rows = np.flatnonzero(ok)
    xx = x[ok]
    q = bn.q[rows]
    B = np.clip((xx[:, None] >= q[:, 1:NB]).sum(1), 0, NB - 1)    # observed bin 0..19
    lo_e = q[np.arange(len(rows)), B]
    hi_e = q[np.arange(len(rows)), B + 1]
    b = row.b[tmpl][rows]
    cell = row.cell[rows]; slc = row.slice[rows]
    cells = sorted(set(row.cell.tolist())); slices = sorted(set(row.slice.tolist()))
    ci = np.searchsorted(cells, cell); si = np.searchsorted(slices, slc)
    nc, ns = len(cells), len(slices)

    def unpack(p):
        A = p[0]; lam = p[1:1 + nc]; us = np.concatenate([[0.0], p[1 + nc:]])
        return A, lam, us

    def negll(p, scores=False):
        A, lam, us = unpack(p)
        den = np.maximum(1 + A * (b - 1), 1e-6)
        mu = np.log(den) + lam[ci] + us[si]
        Pb = bn.F(rows, hi_e - mu) - bn.F(rows, lo_e - mu)
        Pb = np.maximum(Pb, 1e-300)
        dP = -(bn.f(rows, hi_e - mu) - bn.f(rows, lo_e - mu))     # dP / dmu
        r = dP / Pb
        g = np.empty_like(p)
        g[0] = np.sum(r * (b - 1) / den)
        g[1:1 + nc] = np.bincount(ci, r, nc)
        g[1 + nc:] = np.bincount(si, r, ns)[1:]
        if not scores:
            return -np.sum(np.log(Pb)), -g
        Sc = np.zeros((len(r), len(p)))
        Sc[:, 0] = r * (b - 1) / den
        Sc[np.arange(len(r)), 1 + ci] = r
        m = si > 0
        Sc[np.flatnonzero(m), 1 + nc + si[m] - 1] = r[m]
        return -np.sum(np.log(Pb)), -g, Sc.T @ Sc

    # BHHH steps (outer product of the per-pair scores as the information matrix): the binned objective is not
    # concave pair by pair at the histogram's resolution, so its observed Hessian is not used (departure D1).
    P = 1 + nc + ns - 1
    p = np.zeros(P)
    conv = False
    nit = 0
    v, g, Sm = negll(p, True)
    for nit in range(1, 31):
        step = np.linalg.solve(Sm, g)
        lam = 1.0
        while lam > 1e-3:
            vn, gn, Sn = negll(p - lam * step, True)
            if vn <= v + 1e-9:
                break
            lam *= 0.5
        if vn > v + 1e-9:
            conv = bool(np.all(np.abs(step) < 0.05 * np.sqrt(np.diag(np.linalg.inv(Sm)))))
            break
        p, v, g, Sm = p - lam * step, vn, gn, Sn
        if np.max(np.abs(lam * step)) < 1e-6 or abs(float(np.dot(step, g))) < 1e-6:
            conv = True
            break
    hs = np.full(P, 0.01); hs[0] = 0.2
    Hn = np.zeros((P, P))
    for k in range(P):
        e = np.zeros(P); e[k] = hs[k]
        Hn[:, k] = (negll(p + e)[1] - negll(p - e)[1]) / (2 * hs[k])
    Hn = 0.5 * (Hn + Hn.T)
    if np.linalg.eigvalsh(Hn).min() > 0:
        Hi = np.linalg.inv(Hn)
        cov = Hi @ Sm @ Hi                     # sandwich with the wide-step Hessian of the smoothed objective
    else:
        cov = np.linalg.inv(Sm)
    return dict(A=float(p[0]), sA=float(math.sqrt(max(cov[0, 0], 0.0))), conv=conv, nit=int(nit), n=len(rows))

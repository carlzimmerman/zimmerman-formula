#!/usr/bin/env python3
"""DR4PG1 second path (criteria section 8): a BINNED per-pair likelihood, written separately from the main estimator.
Each pair's 20 equal-probability bins of its own unsmoothed Newton distribution (histogram CDF of the 2,048 density skies,
conditioned below ln 6); the probability of the observed bin under the L2 shift mu_i; scipy BFGS with an analytic gradient;
the error from the inverse of a finite-difference Hessian.  It uses pg1_lib only for the pair configuration and the raw
histogram CDF tables (Row.CZ, Row.b, Row.cell, Row.slice); none of pg1_lib's fitting, interpolation or design functions.
POST HOC, information only.  kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import math
import numpy as np
from scipy.optimize import minimize

NB = 20
EPS2 = 1e-3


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

    def F(self, rows, y):
        u = (y - self.edges_x[0]) / self.dx
        j = np.clip(np.floor(u).astype(np.int64), 0, self.ng - 1)
        w = np.clip(u - j, 0, 1)
        c = self.cz[rows, j] * (1 - w) + self.cz[rows, j + 1] * w
        c = np.where(u <= 0, 0.0, np.where(u >= self.ng, 1.0, c))
        c = np.where(np.isneginf(y), 0.0, c)
        fl = np.where(np.isneginf(y), 0.0, np.clip(np.exp(np.minimum(y, self.ln6)) / 6.0, 0, 1))
        return (1 - EPS2) * np.clip(c, 0, 1) + EPS2 * fl

    def f(self, rows, y):
        u = (y - self.edges_x[0]) / self.dx
        j = np.clip(np.floor(u).astype(np.int64), 0, self.ng - 1)
        d = np.where((u < 0) | (u >= self.ng) | np.isneginf(y), 0.0, self.dens[rows, j])
        fl = np.where(np.isneginf(y) | (y >= self.ln6), 0.0, np.exp(np.minimum(y, self.ln6)) / 6.0)
        return (1 - EPS2) * d + EPS2 * fl


def second_fit(row, x, tmpl, bn):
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

    def negll(p):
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
        return -np.sum(np.log(Pb)), -g

    p0 = np.zeros(1 + nc + ns - 1)
    res = minimize(negll, p0, jac=True, method="BFGS", options=dict(gtol=1e-6, maxiter=500))
    p = res.x
    P = len(p)
    Hn = np.zeros((P, P))
    for k in range(P):
        h = 1e-4
        e = np.zeros(P); e[k] = h
        Hn[:, k] = (negll(p + e)[1] - negll(p - e)[1]) / (2 * h)
    Hn = 0.5 * (Hn + Hn.T)
    cov = np.linalg.inv(Hn)
    return dict(A=float(p[0]), sA=float(math.sqrt(max(cov[0, 0], 0.0))), conv=bool(res.success), nit=int(res.nit), n=len(rows))

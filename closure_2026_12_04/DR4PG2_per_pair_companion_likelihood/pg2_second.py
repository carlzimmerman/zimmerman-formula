#!/usr/bin/env python3
"""DR4PG2 second path (criteria section 7): a different numerical route to the same likelihood, written separately.
- the kernel-jitter average of ln p is an 8-node Gauss-Hermite quadrature over N(0, h^2) (the main path samples 16 fixed
  jitters per pair);
- its own linear interpolation of the tables (flattened take), its own state-weight polynomials from the stored counts and
  a_j (it does not use pg2_lib.Row.W, pis, _parts, design, mu_of, fit or P._gather);
- scipy L-BFGS-B with the bound 0 <= f <= 2 and its own analytic gradient;
- error: the sandwich with a finite-difference Hessian of that gradient.
It reads the same table files and the row's configuration arrays (cell, slice, b_T).
POST HOC, information only.  kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import math
import numpy as np
from scipy.optimize import minimize

NGH = 8
FMAX = 2.0
FT = 1.5


class Tabs:
    def __init__(self, row, x0, dx, ng, nb, eps, hk):
        self.row, self.x0, self.dx, self.ng, self.nb, self.eps = row, x0, dx, ng, nb, eps
        t, w = np.polynomial.hermite.hermgauss(NGH)
        self.e = math.sqrt(2.0) * hk * t
        self.we = w / math.sqrt(math.pi)
        n = row.n
        cnt = np.asarray(row.cnt, float)                  # (n, 4, nb)
        a = np.asarray(row.aj, float)
        tot = cnt.sum(2)
        sfr = tot / np.maximum(tot.sum(1, keepdims=True), 1e-300)
        c = cnt + sfr[:, :, None]
        a1, a2 = a[:, 0], a[:, 1]
        # prior of each state at the table population (f = 1.5), and its polynomial in f, per pair
        pT = np.stack([(1 - FT * a1) * (1 - FT * a2), FT * a1 * (1 - FT * a2), (1 - FT * a1) * FT * a2,
                       FT * a1 * FT * a2], 1)                                       # (n, 4)
        poly = np.zeros((n, 4, 3))
        poly[:, 0] = np.stack([np.ones(n), -(a1 + a2), a1 * a2], 1)
        poly[:, 1] = np.stack([np.zeros(n), a1, -a1 * a2], 1)
        poly[:, 2] = np.stack([np.zeros(n), a2, -a1 * a2], 1)
        poly[:, 3] = np.stack([np.zeros(n), np.zeros(n), a1 * a2], 1)
        ratio = np.where(pT[:, :, None] > 0, c / np.where(pT[:, :, None] > 0, pT[:, :, None], 1.0), 0.0)   # (n, 4, nb)
        # coefficient of f^k for component (none, one-star, both) in bin b: K[n, b, comp, k]
        K = np.zeros((n, nb, 3, 3))
        for st, comp in ((0, 0), (1, 1), (2, 1), (3, 2)):
            K[:, :, comp, :] += ratio[:, st, :, None] * poly[:, st, None, :]
        self.K = K

    def interp(self, tabflat, ridx, y):
        """linear interpolation of tabflat ((rows * ng), c) at y (m, q) for table rows ridx (m,); zero off the grid."""
        u = (y - self.x0) / self.dx
        off = (u < 0) | (u > self.ng - 1)
        i0 = np.clip(np.floor(u), 0, self.ng - 2).astype(np.int64)
        w = np.clip(u - i0, 0.0, 1.0)
        base = ridx[:, None] * self.ng + i0
        lo = np.take(tabflat, base, axis=0).astype(np.float64)
        hi = np.take(tabflat, base + 1, axis=0).astype(np.float64)
        r = lo + (hi - lo) * w[..., None]
        r[off] = 0.0
        return r


def second_fit(row, x, bins, tmpl, tb, maxiter=300):
    np.seterr(divide="ignore", invalid="ignore", over="ignore")
    ng, nb, eps = tb.ng, tb.nb, tb.eps
    n = row.n
    TNf = np.asarray(row.TN).reshape(n * ng, 3) if not hasattr(tb, "_tn") else tb._tn
    tb._tn = TNf
    if not hasattr(tb, "_st"):
        tb._st = np.asarray(row.ST).reshape(n * nb * ng, 3); tb._bt = np.asarray(row.BT).reshape(n * nb * ng, 3)
    ok = np.isfinite(x)
    rows = np.flatnonzero(ok); xx = x[ok]; bb = np.asarray(bins)[ok].astype(np.int64)
    b = row.b[tmpl][rows]
    cells = sorted(set(row.cell.tolist())); slices = sorted(set(row.slice.tolist()))
    ci = np.searchsorted(cells, row.cell[rows]); si = np.searchsorted(slices, row.slice[rows])
    nc, ns = len(cells), len(slices)
    Kc = tb.K[rows, bb]                                     # (m, 3, 3)
    ln6 = math.log(6.0)
    ridx_s = rows * nb + bb

    def unpack(p):
        return p[0], p[1:1 + nc], np.concatenate([[0.0], p[1 + nc:1 + nc + ns - 1]]), p[-1]

    def comp_terms(p):
        A, lam, us, f = unpack(p)
        den = np.maximum(1 + A * (b - 1), 1e-6)
        mu = np.log(den) + lam[ci] + us[si]
        y = xx[:, None] + tb.e[None, :] - mu[:, None]
        vN = tb.interp(TNf, rows, y)
        vS = tb.interp(tb._st, ridx_s, y)
        vB = tb.interp(tb._bt, ridx_s, y)
        w = Kc[:, :, 0] + Kc[:, :, 1] * f + Kc[:, :, 2] * f * f              # (m, 3)
        dw = Kc[:, :, 1] + 2 * Kc[:, :, 2] * f
        W = np.maximum(w.sum(1), 1e-300); dW = dw.sum(1)
        pr = w / W[:, None]
        dpr = (dw * W[:, None] - w * dW[:, None]) / W[:, None] ** 2
        fl = np.where(y < ln6, np.exp(np.minimum(y, ln6)) / 6.0, 0.0)
        pv = (1 - eps) * (pr[:, 0, None] * vN[..., 0] + pr[:, 1, None] * vS[..., 0] + pr[:, 2, None] * vB[..., 0]) + eps * fl
        pd = (1 - eps) * (pr[:, 0, None] * vN[..., 1] + pr[:, 1, None] * vS[..., 1] + pr[:, 2, None] * vB[..., 1]) + eps * fl
        pf = (1 - eps) * (dpr[:, 0, None] * vN[..., 0] + dpr[:, 1, None] * vS[..., 0] + dpr[:, 2, None] * vB[..., 0])
        pv = np.maximum(pv, 1e-300)
        ll = (np.log(pv) * tb.we).sum(1)
        smu = (-(pd / pv) * tb.we).sum(1)                   # d ll / d mu
        sf = ((pf / pv) * tb.we).sum(1)
        return ll, smu, sf, den

    def scores(p):
        A = p[0]
        ll, smu, sf, den = comp_terms(p)
        m = len(ll)
        Sc = np.zeros((m, len(p)))
        Sc[:, 0] = smu * (b - 1) / den
        Sc[np.arange(m), 1 + ci] = smu
        k = si > 0
        Sc[np.flatnonzero(k), 1 + nc + si[k] - 1] = smu[k]
        Sc[:, -1] = sf
        return ll, Sc

    def obj(p):
        ll, Sc = scores(p)
        return -ll.sum(), -Sc.sum(0)

    p0 = np.zeros(1 + nc + ns - 1 + 1); p0[-1] = 1.0
    bnds = [(None, None)] * (len(p0) - 1) + [(0.0, FMAX)]
    r = minimize(obj, p0, jac=True, method="L-BFGS-B", bounds=bnds,
                 options=dict(maxiter=maxiter, ftol=1e-13, gtol=1e-6, maxcor=30))
    p = r.x
    ll, Sc = scores(p)
    free = np.ones(len(p), bool)
    g_f = Sc[:, -1].sum()
    if (p[-1] <= 1e-9 and g_f < 0) or (p[-1] >= FMAX - 1e-9 and g_f > 0):
        free[-1] = False
    P_ = len(p)
    hs = np.full(P_, 1e-3); hs[0] = 1e-2; hs[-1] = 1e-3
    H = np.zeros((P_, P_))
    for k in range(P_):
        if not free[k]:
            continue
        e = np.zeros(P_); e[k] = hs[k]
        lo_ = p - e
        if k == P_ - 1 and lo_[k] < 0:
            g1 = -obj(p + e)[1]; g0 = -obj(p)[1]
            H[:, k] = (g1 - g0) / hs[k]
        else:
            H[:, k] = (-obj(p + e)[1] + obj(lo_)[1]) / (2 * hs[k])
    Hf = 0.5 * (H + H.T)[np.ix_(free, free)]
    S = (Sc[:, free].T @ Sc[:, free])
    try:
        Hi = np.linalg.inv(Hf)
        cov = Hi @ S @ Hi
        sA = math.sqrt(max(cov[0, 0], 0.0))
    except np.linalg.LinAlgError:
        sA = float("nan")
    return dict(A=float(p[0]), sA=float(sA), f=float(p[-1]), conv=bool(r.success), nit=int(r.nit), n=len(rows))

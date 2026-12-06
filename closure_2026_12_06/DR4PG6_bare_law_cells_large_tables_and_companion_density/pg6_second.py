#!/usr/bin/env python3
"""DR4PG6 second path: DR4PG3's / DR4PG4's second path (pg3_second.second_fit, copied below with one change) for this
lane's rows: the companion states are read from their planted densities (fix 1) with this file's own central differences
and own masses, instead of D2's shift.  Its own Gauss-Hermite quadrature over the kernel width, own interpolation in x and
A (scipy CubicHermiteSpline), own state weights, L-BFGS-B and finite-difference sandwich are DR4PG3's unchanged.  Tables
are read through memory maps opened per access.
POST HOC (the data velocities were seen by DR4PG1), information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import math, os
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg4_lib as L  # noqa: E402
sys.path.pop(0)
sys.path.insert(0, L.PG3)
import pg3_second as S3  # noqa: E402  (read-only)
sys.path.pop(0)
FMAX = S3.FMAX
TAU = 0.001


class Tabs6(S3.Tabs):
    def __init__(self, row6):
        S3.TAU = row6.tau
        n, ng, nb, kk = row6.n, L.NG, L.NB, len(row6.nodes)
        super().__init__(row6, L.X0, L.DX, L.NG, L.NB, L.EPS, L.Q.HK)
        self.NAf = L.LazyMap(row6.NA.path, (n * ng, kk, 3))
        self.SAf = L.LazyMap(row6.SA.path, (n * nb * ng, kk))
        self.BAf = L.LazyMap(row6.BA.path, (n * nb * ng, kk))
        keep = ((L.X0 + L.DX * np.arange(ng)) < math.log(6.0)).astype(float)
        self.MS = np.empty((n * nb, kk)); self.MB = np.empty((n * nb, kk))
        for T_, M in ((row6.SA, self.MS), (row6.BA, self.MB)):
            for a0 in range(0, n * nb, 6000):
                a1 = min(n * nb, a0 + 6000)
                v = np.asarray(T_[a0:a1], dtype=np.float64)
                nbar = v.sum(2) / kk
                sw = nbar / (nbar + row6.tau) * keep
                M[a0:a1] = np.einsum("ix,ixk->ik", sw, v - nbar[:, :, None]) * L.DX

    def lin(self, flat, ridx, y):
        u = (y - self.x0) / self.dx
        off = (u < 0) | (u > self.ng - 1)
        i0 = np.clip(np.floor(u), 0, self.ng - 2).astype(np.int64)
        w = np.clip(u - i0, 0.0, 1.0)
        bidx = ridx[:, None] * self.ng + i0
        lo = flat.take(bidx).astype(np.float64)
        hi = flat.take(bidx + 1).astype(np.float64)
        sh = w.shape + (1,) * (lo.ndim - w.ndim)
        r = lo + (hi - lo) * w.reshape(sh)
        r[off] = 0.0
        return r


def second_fit(row3, x, bins, tb, maxiter=300):
    global TAU
    TAU = row3.tau
    np.seterr(divide="ignore", invalid="ignore", over="ignore")
    base = row3.base
    eps, nb, dx = tb.eps, tb.nb, tb.dx
    ok = np.isfinite(x)
    rows = np.flatnonzero(ok); xx = x[ok]; bb = np.asarray(bins)[ok].astype(np.int64)
    cells = sorted(set(base.cell.tolist())); slices = sorted(set(base.slice.tolist()))
    ci = np.searchsorted(cells, base.cell[rows]); si = np.searchsorted(slices, base.slice[rows])
    nc, ns = len(cells), len(slices)
    Kc = tb.K[rows, bb]
    ln6 = math.log(6.0)
    rs = rows * nb + bb
    amin, amax = float(tb.nodes[0]), float(tb.nodes[-1])

    def comp_terms(p):
        A, lam, us, f = p[0], p[1:1 + nc], np.concatenate([[0.0], p[1 + nc:1 + nc + ns - 1]]), p[-1]
        mu = lam[ci] + us[si]
        y = xx[:, None] + tb.e[None, :] - mu[:, None]
        w, w1 = tb.wA(A)
        nn = tb.lin(tb.NAf, rows, y)                     # (m, q, K, 3)
        nbar = nn.sum(2) / nn.shape[2]

        def taper_norm(c0, c1, i0_, i1_, iA, Mrow):
            c0p = np.clip(c0, 0.0, None)
            sw = c0p / (c0p + TAU)
            dsw = TAU * c1 / (c0p + TAU) ** 2
            V = c0 + sw * i0_
            Vy = c1 + dsw * i0_ + sw * i1_
            VA = sw * iA
            mm = 1.0 + Mrow @ w; mA = Mrow @ w1
            v = V / mm[:, None]; dv = Vy / mm[:, None]; av = VA / mm[:, None] - V * (mA / mm ** 2)[:, None]
            bad = v < 0
            v[bad] = 0; dv[bad] = 0; av[bad] = 0
            return v, dv, av
        vN, dN, aN = taper_norm(nbar[..., 0], nbar[..., 1], nn[..., 0] @ w - nbar[..., 0], nn[..., 1] @ w - nbar[..., 1],
                                nn[..., 0] @ w1, tb.MN[rows])

        def comp(Tf, Mtab):
            """Fix 1: the companion state's planted density (value channel; own central differences in x), tapered toward
            the node mean and normalised with this file's own masses."""
            v0 = tb.lin(Tf, rs, y); vp = tb.lin(Tf, rs, y + dx); vm = tb.lin(Tf, rs, y - dx)      # (m, q, K)
            d1 = (vp - vm) / (2 * dx)
            nb0 = v0.sum(2) / v0.shape[2]; nb1 = d1.sum(2) / d1.shape[2]
            return taper_norm(nb0, nb1, v0 @ w - nb0, d1 @ w - nb1, v0 @ w1, Mtab[rs])
        vS, dS, aS = comp(tb.SAf, tb.MS)
        vB, dB, aB = comp(tb.BAf, tb.MB)
        wv = Kc[:, :, 0] + Kc[:, :, 1] * f + Kc[:, :, 2] * f * f
        dw = Kc[:, :, 1] + 2 * Kc[:, :, 2] * f
        W = np.maximum(wv.sum(1), 1e-300); dW = dw.sum(1)
        pr = wv / W[:, None]
        dpr = (dw * W[:, None] - wv * dW[:, None]) / W[:, None] ** 2
        fl = np.where(y < ln6, np.exp(np.minimum(y, ln6)) / 6.0, 0.0)
        e1 = 1 - eps
        pv = e1 * (pr[:, 0, None] * vN + pr[:, 1, None] * vS + pr[:, 2, None] * vB) + eps * fl
        pd = e1 * (pr[:, 0, None] * dN + pr[:, 1, None] * dS + pr[:, 2, None] * dB) + eps * fl
        pa = e1 * (pr[:, 0, None] * aN + pr[:, 1, None] * aS + pr[:, 2, None] * aB)
        pf = e1 * (dpr[:, 0, None] * vN + dpr[:, 1, None] * vS + dpr[:, 2, None] * vB)
        pv = np.maximum(pv, 1e-300)
        ll = (np.log(pv) * tb.we).sum(1)
        smu = (-(pd / pv) * tb.we).sum(1)
        sA = ((pa / pv) * tb.we).sum(1)
        sf = ((pf / pv) * tb.we).sum(1)
        return ll, smu, sA, sf

    def scores(p):
        ll, smu, sA, sf = comp_terms(p)
        m = len(ll)
        Sc = np.zeros((m, len(p)))
        Sc[:, 0] = sA
        Sc[np.arange(m), 1 + ci] = smu
        k = si > 0
        Sc[np.flatnonzero(k), 1 + nc + si[k] - 1] = smu[k]
        Sc[:, -1] = sf
        return ll, Sc

    def obj(p):
        ll, Sc = scores(p)
        return -ll.sum(), -Sc.sum(0)

    p0 = np.zeros(1 + nc + ns - 1 + 1); p0[-1] = 1.0
    bnds = [(amin, amax)] + [(None, None)] * (len(p0) - 2) + [(0.0, FMAX)]
    r = minimize(obj, p0, jac=True, method="L-BFGS-B", bounds=bnds, options=dict(maxiter=maxiter, ftol=1e-13, gtol=1e-6, maxcor=30))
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
            H[:, k] = (-obj(p + e)[1] + obj(p)[1]) / hs[k]
        else:
            H[:, k] = (-obj(p + e)[1] + obj(lo_)[1]) / (2 * hs[k])
    Hf = 0.5 * (H + H.T)[np.ix_(free, free)]
    S = Sc[:, free].T @ Sc[:, free]
    try:
        Hi = np.linalg.inv(Hf)
        sA = math.sqrt(max((Hi @ S @ Hi)[0, 0], 0.0))
    except np.linalg.LinAlgError:
        sA = float("nan")
    return dict(A=float(p[0]), sA=float(sA), f=float(p[-1]), conv=bool(r.success), nit=int(r.nit), n=len(rows),
                at_bound=bool(p[0] <= amin + 1e-9 or p[0] >= amax - 1e-9))

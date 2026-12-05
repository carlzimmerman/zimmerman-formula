#!/usr/bin/env python3
"""DR4PG3 second path (criteria section 7): a different numerical route to the same likelihood, written separately.
- the kernel-jitter average of ln p is an 8-node Gauss-Hermite quadrature over N(0, h^2) (the main path: 16 fixed jitters);
- its own linear interpolation of the tables in x (flattened take) and its own central differences of the node differences;
- the taper and exact normalisation of DEPARTURES.md D1, with its own masses; D2's shifted companion states with its own
  Simpson masses below ln 6;
- its own interpolation in A: the Catmull-Rom curve built by scipy's CubicHermiteSpline on unit vectors (the main path
  codes the Hermite basis by hand);
- its own state-weight polynomials from the stored counts and a_j (it does not use pg2_lib.Row.W / pis or anything of
  pg3_lib's fit, _parts, _comp_N, _comp_SB, cr_weights, _idx);
- scipy L-BFGS-B with 0 <= f <= 2 and A_min <= A <= A_max, its own analytic gradient; error by the sandwich with a
  finite-difference Hessian of that gradient.
It reads the same table files and the row's configuration arrays (cell, slice, counts, a_j).
POST HOC (the data velocities were seen by DR4PG1), information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import math, os
import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import minimize

NGH = 8
FMAX = 2.0
FT = 1.5
TAU = 0.01   # DEPARTURES.md D1 (taper toward the node mean; exact normalisation)


class Tabs:
    def __init__(self, row3, x0, dx, ng, nb, eps, hk):
        base = row3.base
        self.row3, self.x0, self.dx, self.ng, self.nb, self.eps = row3, x0, dx, ng, nb, eps
        t, w = np.polynomial.hermite.hermgauss(NGH)
        self.e = math.sqrt(2.0) * hk * t
        self.we = w / math.sqrt(math.pi)
        n = base.n
        self.n = n
        cnt = np.asarray(base.cnt, float)
        a = np.asarray(base.aj, float)
        tot = cnt.sum(2)
        sfr = tot / np.maximum(tot.sum(1, keepdims=True), 1e-300)
        c = cnt + sfr[:, :, None]
        a1, a2 = a[:, 0], a[:, 1]
        pT = np.stack([(1 - FT * a1) * (1 - FT * a2), FT * a1 * (1 - FT * a2), (1 - FT * a1) * FT * a2, FT * a1 * FT * a2], 1)
        poly = np.zeros((n, 4, 3))
        poly[:, 0] = np.stack([np.ones(n), -(a1 + a2), a1 * a2], 1)
        poly[:, 1] = np.stack([np.zeros(n), a1, -a1 * a2], 1)
        poly[:, 2] = np.stack([np.zeros(n), a2, -a1 * a2], 1)
        poly[:, 3] = np.stack([np.zeros(n), np.zeros(n), a1 * a2], 1)
        ratio = np.where(pT[:, :, None] > 0, c / np.where(pT[:, :, None] > 0, pT[:, :, None], 1.0), 0.0)
        K = np.zeros((n, nb, 3, 3))
        for st, comp in ((0, 0), (1, 1), (2, 1), (3, 2)):
            K[:, :, comp, :] += ratio[:, st, :, None] * poly[:, st, None, :]
        self.K = K
        nodes = np.asarray(row3.nodes, float)
        self.nodes = nodes
        kk = len(nodes)
        dA = nodes[1] - nodes[0]
        tang = np.zeros((kk, kk))
        for j in range(kk):
            lo, hi = max(j - 1, 0), min(j + 1, kk - 1)
            tang[j, hi] += 1.0 / ((hi - lo) * dA)
            tang[j, lo] -= 1.0 / ((hi - lo) * dA)
        self.spl = CubicHermiteSpline(nodes, np.eye(kk), tang, axis=0)
        self.dspl = self.spl.derivative()
        self.NAf = np.asarray(row3.NA).reshape(n * ng, kk, 3)
        self.STf = np.asarray(base.ST).reshape(n * nb * ng, 3)
        self.BTf = np.asarray(base.BT).reshape(n * nb * ng, 3)
        # own masses (D1): M_k = int_{x < ln 6} s (N_k - Nbar) dx (bin sums)
        xg = x0 + dx * np.arange(ng)
        keep = (xg < math.log(6.0)).astype(float)
        self.MN = np.empty((n, kk))
        for a0 in range(0, n, 1500):
            a1 = min(n, a0 + 1500)
            v = np.asarray(row3.NA[a0:a1, :, :, 0], dtype=np.float64)
            nbar = v.sum(2) / kk
            sw = nbar / (nbar + TAU) * keep
            self.MN[a0:a1] = np.einsum("ix,ixk->ik", sw, v - nbar[:, :, None]) * dx
        self.DEL = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), "work", "tables", f"{row3.tm}_DEL.npy"))

    def wA(self, A):
        return np.asarray(self.spl(A), float), np.asarray(self.dspl(A), float)

    def lin(self, flat, ridx, y):
        """linear interpolation in x of flat ((rows * ng), ...) at y (m, q); zero off the grid."""
        u = (y - self.x0) / self.dx
        off = (u < 0) | (u > self.ng - 1)
        i0 = np.clip(np.floor(u), 0, self.ng - 2).astype(np.int64)
        w = np.clip(u - i0, 0.0, 1.0)
        bidx = ridx[:, None] * self.ng + i0
        lo = np.take(flat, bidx, axis=0).astype(np.float64)
        hi = np.take(flat, bidx + 1, axis=0).astype(np.float64)
        sh = w.shape + (1,) * (lo.ndim - w.ndim)
        r = lo + (hi - lo) * w.reshape(sh)
        r[off] = 0.0
        return r


def second_fit(row3, x, bins, tb, maxiter=300):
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

        dl = tb.DEL[rows]

        def comp(T0f, st):
            """D2: DR4PG2's table at y - delta(A), normalised below ln 6 (own Simpson mass, exact mass derivative)."""
            d = dl[:, :, st] @ w; dA_ = dl[:, :, st] @ w1
            t0 = tb.lin(T0f, rs, y - d[:, None])
            pts = np.stack([ln6 - d, ln6 - d / 2, np.full(len(d), ln6)], 1)
            tp = tb.lin(T0f, rs, pts)[..., 0]
            mm = 1.0 - d / 6.0 * (tp[:, 0] + 4 * tp[:, 1] + tp[:, 2])
            mA = -tp[:, 0] * dA_
            v = t0[..., 0] / mm[:, None]
            dv = t0[..., 1] / mm[:, None]
            av = -t0[..., 1] * dA_[:, None] / mm[:, None] - t0[..., 0] * (mA / mm ** 2)[:, None]
            bad = v < 0
            v[bad] = 0; dv[bad] = 0; av[bad] = 0
            return v, dv, av
        vS, dS, aS = comp(tb.STf, 1)
        vB, dB, aB = comp(tb.BTf, 2)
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

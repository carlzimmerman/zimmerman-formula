#!/usr/bin/env python3
"""QW6_BOLTZ3_RECONCILE part: the line-of-sight projection, repaired.

The predecessor's projection (qw5_tc_solve_core._bessel_core) carries three defects, measured in
development before FROZEN_CRITERIA was written (DEPARTURES D3):

  (b1) its rescaling CLIPS the accumulated log-scale at +5 (`np.clip(..., -700.0, 5.0)`), so every
       j_l whose Miller scale exceeds e^5 saturates: measured against scipy.spherical_jn the
       relative error is 1.8e-3 at l=2, 3.4e-2 at l=10, 5.5e-1 at l=100, 4.8e-1 at l=500 and
       1.9e+28 at l=700;
  (b2) its Lmax = max(lmax+200, ceil(max(x))+20) is not guaranteed to exceed max(x) by the buffer
       Miller's algorithm needs, so the downward recurrence is not in its minimal-solution regime;
  (b3) the k-quadrature is first order: np.gradient weights (full weight at the two end cells) on an
       unrefined grid, so the Bessel phase d(k chi) = 2 pi at chi = 14 Gpc is undersampled.

This module reimplements the same algorithm with (i) the clip bounded at +300 (unreachable: the
true j_l <= 1), (ii) Lmax = max(lmax, ceil(x_max)) + 60, (iii) the k-axis split into blocks whose
own Lmax exceeds their own x_max -- the SAME algorithm applied block by block, exact within the
machine precision of the recurrence (for l > Lmax_block - 60 the block's j_l is below 1e-30 and is
dropped), (iv) a cubic-spline interpolation of the four line-of-sight sources in ln k onto a grid
refined by n_ref, and (v) exact trapezoid weights with half-ends.

kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import numpy as np
from scipy.interpolate import CubicSpline


def _bessel_core(x, Lmax, lmax, norm=None, sink=None, clip_hi=300.0):
    """Downward (Miller) recurrence j_{l-1} = (2l+1)/x j_l - j_{l+1} with per-point log rescaling.
    Pass 1 (norm=None) returns (logC, sign); pass 2 calls sink(l, j_l) for l = 0..lmax."""
    x = np.maximum(np.asarray(x, dtype=float), 1e-12)
    p2 = np.zeros_like(x)
    p1 = np.ones_like(x)
    logscale = np.zeros_like(x)
    for l in range(Lmax, 0, -1):
        p2, p1 = p1, ((2.0 * l + 1.0) / x) * p1 - p2
        m = np.maximum(np.abs(p1), np.abs(p2))
        big = m > 1e60
        m = np.where(big, m, 1.0)
        p1 = p1 / m
        p2 = p2 / m
        logscale = logscale + np.log(m)
        if norm is not None and l - 1 <= lmax:
            sink(l - 1, norm[1] * p1 * np.exp(np.clip(logscale + norm[0], -700.0, clip_hi)))
    if norm is not None:
        return None
    j0 = np.where(x > 1e-8, np.sin(x) / np.maximum(x, 1e-30), 1.0 - x ** 2 / 6.0)
    logC = np.log(np.abs(j0)) - np.log(np.maximum(np.abs(p1), 1e-300)) - logscale
    sign = np.sign(j0) * np.sign(p1)
    return (logC, np.where(sign == 0, 1.0, sign))


def bessel_l(x, lmax, legacy=False):
    """dict l -> j_l(x) for l = 2..lmax (used by the B1 instrument)."""
    x = np.atleast_1d(np.asarray(x, dtype=float))
    xmax = float(np.max(x))
    Lmax = int(max(lmax + 200, np.ceil(xmax) + 20)) if legacy else \
        int(max(lmax, np.ceil(xmax) + 60.0 + 3.0 * max(xmax, 1.0) ** (1.0 / 3.0)))
    norm = _bessel_core(x, Lmax, 0)
    out = {}

    def sink(l, jl):
        if 2 <= l <= lmax:
            out[l] = jl
    _bessel_core(x, Lmax, lmax, norm=norm, sink=sink)
    return out


def project_TT_TE_EE(k, los, lmax, As, ns, kp=0.05, eta0=None, n_ref=16, eta_thin=1,
                     legacy=False, legacy_weights=False, n_blocks=4, blocks=None):
    eta = np.asarray(los["eta"])
    S0, S1, S2, SE = (np.asarray(los[q]) for q in ("S0", "S1", "S2", "SE"))
    if eta0 is None:
        eta0 = eta.max()
    chi = eta0 - eta
    good = chi > 1e-6
    eta, chi = eta[good], chi[good]
    S0, S1, S2, SE = S0[good], S1[good], S2[good], SE[good]
    if eta_thin > 1:
        sl = slice(None, None, eta_thin)
        eta, chi = eta[sl], chi[sl]
        S0, S1, S2, SE = S0[sl], S1[sl], S2[sl], SE[sl]
    w = np.zeros_like(eta)
    w[1:-1] = 0.5 * (eta[2:] - eta[:-2])
    w[0] = 0.5 * (eta[1] - eta[0])
    w[-1] = 0.5 * (eta[-1] - eta[-2])
    dS1 = np.gradient(S1, eta, axis=0)
    lnk = np.log(k)
    n_k = len(k)
    if legacy:
        lnk_f, n_k_f = lnk.copy(), n_k
        S0f, S1f, S2f, SEf, dS1f = S0, S1, S2, SE, dS1
    else:
        n_k_f = (n_k - 1) * n_ref + 1
        lnk_f = np.linspace(lnk[0], lnk[-1], n_k_f)
        S0f, S1f, S2f, SEf, dS1f = (CubicSpline(lnk, np.asarray(F), axis=1)(lnk_f)
                                    for F in (S0, S1, S2, SE, dS1))
    k_f = np.exp(lnk_f)
    STf = S0f + S2f - dS1f / k_f[None, :]
    dlnk_f = np.gradient(lnk_f)
    if not legacy_weights:
        dlnk_f[0] *= 0.5
        dlnk_f[-1] *= 0.5
    d2 = As * (k_f / kp) ** (ns - 1.0)
    n_eta = len(eta)
    DT = np.zeros((lmax + 1, n_k_f))
    DE = np.zeros((lmax + 1, n_k_f))
    if legacy or n_blocks <= 1:
        edges = [0, n_k_f]
    else:
        if blocks is not None:
            edges = [int(np.searchsorted(lnk_f, np.log(b))) for b in blocks]
        else:
            edges = np.linspace(0, n_k_f, n_blocks + 1).astype(int)
        edges = [0] + [e for e in edges if 0 < e < n_k_f] + [n_k_f]
    for a, b in zip(edges[:-1], edges[1:]):
        if b <= a:
            continue
        x = np.maximum(k_f[None, a:b] * chi[:, None], 1e-9).ravel()
        shape = (n_eta, b - a)
        wST = (w[:, None] * STf[:, a:b]).ravel()
        wSE = (w[:, None] * SEf[:, a:b] / np.maximum(x.reshape(shape), 1e-12) ** 2).ravel()
        xmax = float(np.max(x))
        if legacy:
            Lmax = int(max(lmax + 200, np.ceil(xmax) + 20))
            cl = 5.0
        else:
            Lmax = int(max(lmax, np.ceil(xmax) + 60.0 + 3.0 * max(xmax, 1.0) ** (1.0 / 3.0)))
            cl = 300.0
        norm = _bessel_core(x, Lmax, 0, clip_hi=cl)

        def sink(l, jl, a=a, b=b, shape=shape, wST=wST, wSE=wSE):
            if 2 <= l <= lmax:
                jf = jl.reshape(shape)
                DT[l, a:b] = np.sum(jf * wST.reshape(shape), axis=0)
                DE[l, a:b] = np.sum(jf * wSE.reshape(shape), axis=0)
        _bessel_core(x, Lmax, lmax, norm=norm, sink=sink, clip_hi=cl)
    lp = np.arange(lmax + 1, dtype=float)
    fact = np.sqrt(np.maximum((lp + 2) * (lp + 1) * lp * (lp - 1), 0.0))
    DE *= (0.75 * fact)[:, None]
    clT = 4 * np.pi * np.einsum("lk,k->l", DT ** 2, d2 * dlnk_f, optimize=True)
    clE = 4 * np.pi * np.einsum("lk,k->l", DE ** 2, d2 * dlnk_f, optimize=True)
    clTE = 4 * np.pi * np.einsum("lk,k->l", DT * DE, d2 * dlnk_f, optimize=True)
    return clT, clTE, clE, DT, DE

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

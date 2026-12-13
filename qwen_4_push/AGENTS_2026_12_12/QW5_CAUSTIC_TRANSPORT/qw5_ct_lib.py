#!/usr/bin/env python3
"""QW5_CAUSTIC_TRANSPORT / qw5_ct_lib.py

Shared definitions for the lane: the shell measure, its pairings, the enclosed charge,
the count ledger, the analytic fold flow, the exact cusp density, and the record's band
estimator (D8 of FROZEN_CRITERIA.md, reimplemented from its printed formulas).

No dynamics and no device: everything here is a function of recorded or prescribed state.
Adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
"""
import math

import numpy as np

KMS = 1.022712165          # kpc/Gyr per km/s (CSD1/QW4: 1 / 0.977792)
WS = (0.05, 0.10, 0.20)
_TRAPZ = getattr(np, "trapezoid", np.trapz)   # numpy 1.x has only trapz
TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never\n"
               "pooled; adopts nothing; changes no gate word.")


# ---------------------------------------------------------------- the shell measure (D1-D4)
def pairing(m, r, psi):
    """<mu, psi> = sum_i m_i psi(r_i).  D3."""
    m = np.asarray(m, float)
    r = np.asarray(r, float)
    return float(np.sum(m * np.asarray(psi(r), float)))


def enclosed(m, r, R):
    """Q(R) = <mu, chi_R>, the inclusive indicator convention (D4: r_i == R counts)."""
    m = np.asarray(m, float)
    r = np.asarray(r, float)
    return float(np.sum(m[r <= R]))


def enclosed_strict(m, r, R):
    """The strict variant r_i < R.  Never a reading; the twin T3 and the sensitivity."""
    m = np.asarray(m, float)
    r = np.asarray(r, float)
    return float(np.sum(m[r < R]))


def ledger_of_step(m, r0, r1, R0, R1):
    """S3a for one step from the side sets alone: (Q1-Q0, q_in, q_out) with the per-step
    net crossing definition (a shell that leaves and returns within the step contributes
    zero, which is what the side sets see and what the device's event ledger also sums to)."""
    m = np.asarray(m, float)
    r0 = np.asarray(r0, float)
    r1 = np.asarray(r1, float)
    side0 = r0 <= R0
    side1 = r1 <= R1
    q_in = float(np.sum(m[~side0 & side1]))
    q_out = float(np.sum(m[side0 & ~side1]))
    dQ = enclosed(m, r1, R1) - enclosed(m, r0, R0)
    return dQ, q_in, q_out


# ---------------------------------------------------------------- the record's band (D8)
def band_of(r, v, dM, R, w):
    """CSD1's band statistics at radius R: N_out = band mass / band volume, v_out the
    mass-weighted radial velocity.  Formula identical to qw5_surf_lib.band_of."""
    if R <= 0:
        return 0.0, float("nan"), 0.0, 0.0
    r = np.asarray(r, float)
    v = np.asarray(v, float)
    dM = np.asarray(dM, float)
    m = (r >= R) & (r < (1.0 + w) * R)
    vol = (4.0 * math.pi / 3.0) * R ** 3 * ((1.0 + w) ** 3 - 1.0)
    Mo = float(dM[m].sum())
    Nout = Mo / vol if vol > 0 else 0.0
    vout = float((dM[m] * v[m]).sum() / Mo) if Mo > 0 else float("nan")
    return float(Nout), vout, Mo, float(vol)


def rdot_series(t, R, half=0.25):
    """CSD1's local linear estimator of Rdot over +-half Gyr (QW4's rdot_series)."""
    t = np.asarray(t, float)
    R = np.asarray(R, float)
    out = np.full_like(R, np.nan)
    for i in range(len(t)):
        m = np.abs(t - t[i]) <= half
        if m.sum() >= 5 and np.ptp(t[m]) > 0 and (R[m] > 0).all():
            out[i] = np.polyfit(t[m], R[m], 1)[0]
    return out


def identity_estimator(t, R, Q, Nout, vout, half=0.25):
    """QW4's moving-boundary estimator (corrected and slipped), on the admissible segment.
    Returns None if the segment is shorter than 10 outputs."""
    t = np.asarray(t, float)
    R = np.asarray(R, float)
    Q = np.asarray(Q, float)
    Nout = np.asarray(Nout, float)
    vout = np.asarray(vout, float)
    good = (R > 0) & np.isfinite(R) & np.isfinite(Nout) & np.isfinite(vout)
    rd = rdot_series(t, np.where(good, R, 0.0), half)
    m = good & np.isfinite(rd)
    if m.sum() < 10:
        return None
    idx = np.where(m)[0]
    rate = 4.0 * math.pi * R[idx] ** 2 * Nout[idx] * (rd[idx] - vout[idx] * KMS)
    rate_old = 4.0 * math.pi * R[idx] ** 2 * Nout[idx] * (rd[idx] + vout[idx] * KMS)
    dQ = float(Q[idx[-1]] - Q[idx[0]])
    return dict(t0=float(t[idx[0]]), t1=float(t[idx[-1]]), dQ=dQ,
                I=float(_TRAPZ(rate, t[idx])), I_old=float(_TRAPZ(rate_old, t[idx])),
                ratio=float(_TRAPZ(rate, t[idx]) / dQ) if dQ else float("nan"),
                ratio_old=float(_TRAPZ(rate_old, t[idx]) / dQ) if dQ else float("nan"))


# ---------------------------------------------------------------- the analytic fold flow
class FoldFlow:
    """r(lambda,t) = lambda + A(t) lambda^2, A(t) = -t/(2 lambda_0).
    Fold label lambda_*(t) = lambda_0/t, fold radius R_fold = lambda_0/(2t), and the fold
    shell's velocity equals Rdot_fold identically (a tangency: S3c)."""

    def __init__(self, lam0=1.0):
        self.lam0 = float(lam0)

    def A(self, t):
        return -t / (2.0 * self.lam0)

    def Adot(self):
        return -1.0 / (2.0 * self.lam0)

    def r(self, lam, t):
        return lam + self.A(t) * lam * lam

    def v(self, lam, t):
        return self.Adot() * lam * lam

    def lam_star(self, t):
        return self.lam0 / t

    def R_fold(self, t):
        return self.lam0 / (2.0 * t)

    def Rdot_fold(self, t):
        return -self.lam0 / (2.0 * t * t)


def continuum_fold_density(r, A, wfun, lam_star):
    """The exact Eulerian density of a label-continuum on r(lambda) = lambda + A lambda^2,
    rho(r) = (1/4 pi r^2) sum_{roots} w(lambda)/|r'(lambda)|.  A < 0, r < r_* = -1/(4A)."""
    disc = 1.0 + 4.0 * A * r
    if disc <= 0.0 or r <= 0.0:
        return 0.0
    s = math.sqrt(disc)
    l1 = (-1.0 - s) / (2.0 * A)
    l2 = (-1.0 + s) / (2.0 * A)
    rp1 = 1.0 + 2.0 * A * l1
    rp2 = 1.0 + 2.0 * A * l2
    return (wfun(l1) / abs(rp1) + wfun(l2) / abs(rp2)) / (4.0 * math.pi * r * r)


def continuum_band_stats(R, w, A, wfun):
    """Band mass and band-averaged density of the exact cusp density on [R, (1+w)R]."""
    V = (4.0 * math.pi / 3.0) * R ** 3 * ((1.0 + w) ** 3 - 1.0)
    n = 4000
    rr = np.linspace(R, (1.0 + w) * R, n + 1)
    vals = np.array([4.0 * math.pi * r * r * continuum_fold_density(r, A, wfun, None) for r in rr])
    mass = float(_TRAPZ(vals, rr))
    return mass, (mass / V if V > 0 else float("nan")), V


# ---------------------------------------------------------------- crossing events
def crossing_times(rfun, Rfun, t0, t1, grid=4001):
    """All sign changes of rfun(t) - Rfun(t) on [t0,t1], each located by bisection.
    rfun/Rfun take a float and return a float.  Returns [(t_cross, direction)] with
    direction +1 if rfun - Rfun goes negative -> positive (the shell leaves the surface)
    and -1 if it goes positive -> negative (the shell enters)."""
    ts = np.linspace(t0, t1, grid)
    g = np.array([rfun(t) - Rfun(t) for t in ts])
    out = []
    for i in range(len(ts) - 1):
        if g[i] == 0.0:
            continue
        if g[i] * g[i + 1] < 0.0:
            a, b, ga = ts[i], ts[i + 1], g[i]
            for _ in range(200):
                mid = 0.5 * (a + b)
                gm = rfun(mid) - Rfun(mid)
                if ga * gm <= 0.0:
                    b = mid
                else:
                    a, ga = mid, gm
            tc = 0.5 * (a + b)
            # direction: sign of f after the crossing relative to before
            eps = max(1e-12, 1e-9 * abs(tc))
            before = rfun(max(t0, tc - eps)) - Rfun(max(t0, tc - eps))
            after = rfun(tc + eps) - Rfun(tc + eps)
            out.append((float(tc), +1 if after > before else -1))
    return out


# ---------------------------------------------------------------- numerical helpers
def gauss_integrate(f, a, b, n=40):
    """Gauss-Legendre n-point quadrature of f on [a,b] (analytic integrands here)."""
    x, wq = np.polynomial.legendre.leggauss(n)
    xm = 0.5 * (b - a) * x + 0.5 * (b + a)
    return float(0.5 * (b - a) * np.sum(wq * np.array([f(v) for v in xm])))


def five_point_deriv(f, t, h):
    """O(h^4) central first derivative."""
    return (-f(t + 2 * h) + 8 * f(t + h) - 8 * f(t - h) + f(t - 2 * h)) / (12.0 * h)


def loglog_slope(x, y):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    m = (x > 0) & (y > 0) & np.isfinite(x) & np.isfinite(y)
    if m.sum() < 2:
        return float("nan")
    return float(np.polyfit(np.log(x[m]), np.log(y[m]), 1)[0])


def rel_err(a, b, scale=None):
    """Relative difference with an explicit scale (default max(|a|,|b|))."""
    s = scale if scale is not None else max(abs(a), abs(b))
    if s == 0:
        return 0.0 if a == b else float("inf")
    return abs(a - b) / s


# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

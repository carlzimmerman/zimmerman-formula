#!/usr/bin/env python3
"""KLP1 core: kernels, the engine's QUMOND Q2 integral (copied verbatim), and the linear response coefficients of the Sun's
quadrupole, the planetary monopoles and the wide-binary force ratio to each hat function of nu - 1 in ln y.

Contract: FROZEN_CRITERIA.md (commit 87e19e3e77). Information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Rule 6 and P9 stay ADOPTED. Adopts nothing.

Copied (read-only sources, not imported because their modules read files this lane must not touch at import):
  closure_2026_12_03/ARA7_mutation_search_two_readings/engine/ara7_engine.py @ 3c78a1c9e7: _nm1_rar, _nm1_simple, _nm1_mun,
    _nm1_beta, Kernel.yNe, q_kt7 (with frac_gauss reduced to xi = 0), the constants of G1 / G3.
  closure_2026_12_03/ARA7_mutation_search_two_readings/engine/ara7_kernel_only.py @ 3c78a1c9e7: _nm1_exp.
"""
import math

import numpy as np
from scipy.optimize import brentq

# ------------------------------------------------------------------ constants (FROZEN_CRITERIA section 1)
G_SI, M_SUN = 6.67430e-11, 1.98892e30
GM_SUN = G_SI * M_SUN
AU = 1.495978707e11
FOOT = ("canonical", "alt")
A0 = {"canonical": 9.36e-11, "alt": 1.13e-10}            # the lane's footing a0 (Sun and binaries)
A0_ENG_SUN = {"canonical": 9.3603e-11, "alt": 1.1312e-10}  # engine / ARA2 Sun a0 (calibration and audit only)
GEXT = 1.778e-10
GEXT_WB_ENG = 1.9 * 9.36e-11                              # pipeline's GEXT_PHYS (calibration and audit only)
PARK = 5.2e-27
B_MARS, B_SAT = 1.4e-15, 7.0e-15
R_MARS, R_SAT = 1.5237 * AU, 9.5826 * AU
TP6 = {"canonical": 1.0725, "alt": 1.0900}
BANDFLOOR = {"canonical": 1.1614, "alt": 1.1917}


def eta(foot, a0=None, gext=GEXT):
    return gext / (A0[foot] if a0 is None else a0)


def q2_factor(a0):
    """Q2 [s^-2] = 1.5 |q| a0^1.5 / sqrt(G M_sun)"""
    return 1.5 * a0 ** 1.5 / math.sqrt(GM_SUN)


# ------------------------------------------------------------------ kernels (nu - 1), copied from ara7_engine.py / ara7_kernel_only.py
def _nm1_rar(y):
    s = np.sqrt(np.maximum(np.asarray(y, float), 1e-300)); return np.exp(-s) / (-np.expm1(-s))


def _nm1_simple(y):
    y = np.maximum(np.asarray(y, float), 1e-300); return (1 / y) / (np.sqrt(0.25 + 1 / y) + 0.5)


def _nm1_mun(n):
    def f(y):
        t = np.maximum(np.asarray(y, float), 1e-300) ** (-n)
        with np.errstate(over="ignore"):
            inner = np.where(t > 1e100, np.sqrt(np.minimum(t, 1e300)), 2 * t / (np.sqrt(1 + 4 * np.minimum(t, 1e300)) + 1))
        return np.expm1(np.log1p(inner) / n)
    return f


def _nm1_beta(b):
    def f(y):
        y = np.maximum(np.asarray(y, float), 1e-300); return np.expm1(np.log1p(np.minimum(y ** (-b), 1e300)) / (2 * b))
    return f


_xx = np.logspace(-9, 2.85, 400001)
_lyx = np.log(_xx * (-np.expm1(-_xx)))
_lnx = np.log(1.0 / np.expm1(_xx))


def _nm1_exp(y):
    y = np.maximum(np.asarray(y, float), 1e-300); ly = np.log(y)
    out = np.exp(np.interp(ly, _lyx, _lnx))
    lo = ly < _lyx[0]; hi = ly > _lyx[-1]
    out = np.where(lo, 1 / np.sqrt(y) - 0.5, out)
    out = np.where(hi, np.exp(-np.minimum(y, 745.0)), out)
    return out


NM1 = {"nu_RAR": _nm1_rar, "simple": _nm1_simple, "mu_2": _nm1_mun(2), "mu_3": _nm1_mun(3), "mu_4": _nm1_mun(4),
       "mu_5": _nm1_mun(5), "mu_10": _nm1_mun(10), "beta_2.5": _nm1_beta(2.5), "mu_exp": _nm1_exp}
KNAMES = ["nu_RAR", "simple", "mu_2", "mu_3", "mu_4", "mu_5", "mu_10", "beta_2.5", "mu_exp"]


def yNe_of(nm1, et):
    """Kernel.yNe (engine): y nu(y) = eta."""
    return brentq(lambda y: y * (1.0 + float(nm1(np.array([y]))[0])) - et, 1e-12, et + 1e-9, xtol=1e-15, rtol=1e-14)


# ------------------------------------------------------------------ the engine's KT7 integral (verbatim, xi = 0)
def q_kt7(nm1, yNe, nr=20000, nm=200, rmin=1e-7, rmax=1e5):
    u = np.linspace(math.log(rmin), math.log(rmax), nr); r = np.exp(u)
    mu, w = np.polynomial.legendre.leggauss(nm)
    g = (1.0 / r ** 2)[:, None]; M = mu[None, :]
    A = nm1(np.sqrt(yNe * yNe + g * g + 2 * yNe * g * M))
    f = (A * (yNe * (3 * M - 5 * M ** 3) + g * (1 - 3 * M * M))) @ w
    return 1.5 * float(np.trapz(f / r, u))


# ------------------------------------------------------------------ node grid and hat weights
class Grid:
    def __init__(s, per_dex=16, lo=-4.0, hi=9.0, shift=0.0):
        n = int(round((hi - lo) * per_dex)) + 1
        s.l10 = lo + shift / per_dex + np.arange(n) / per_dex
        s.y = 10.0 ** s.l10
        s.ln = np.log(s.y)
        s.d = math.log(10.0) / per_dex
        s.n = n
        s.per_dex = per_dex

    def weights(s, y):
        """for an array y: (j0, w0, j1, w1) with nu(y) - 1 = w0 v_j0 + w1 v_j1 (j1 = -1 when unused)."""
        ly = np.log(np.maximum(np.asarray(y, float), 1e-300)).ravel()
        t = (ly - s.ln[0]) / s.d
        j0 = np.floor(t).astype(np.int64)
        f = t - j0
        w0 = 1.0 - f; w1 = f.copy(); j1 = j0 + 1
        lo = j0 < 0
        j0[lo] = 0; w0[lo] = np.exp(-0.5 * (ly[lo] - s.ln[0])); j1[lo] = -1; w1[lo] = 0.0
        top = j0 >= s.n - 1
        j0[top] = s.n - 1; w0[top] = np.maximum(0.0, 1.0 - (ly[top] - s.ln[-1]) / s.d); j1[top] = -1; w1[top] = 0.0
        return j0, w0, j1, w1

    def accumulate(s, y, wt):
        """sum over points of wt * hat_j(y) -> vector over nodes."""
        j0, w0, j1, w1 = s.weights(y)
        wt = np.asarray(wt, float).ravel()
        out = np.bincount(j0, weights=wt * w0, minlength=s.n)
        m = j1 >= 0
        out += np.bincount(j1[m], weights=wt[m] * w1[m], minlength=s.n)
        return out

    def interp_row(s, y):
        """row r with nu(y) - 1 = r . v for one y."""
        j0, w0, j1, w1 = s.weights(np.array([y]))
        r = np.zeros(s.n); r[j0[0]] += w0[0]
        if j1[0] >= 0:
            r[j1[0]] += w1[0]
        return r

    def nodes_of(s, nm1):
        return np.asarray(nm1(s.y), float)

    def eval_table(s, v, y):
        """nu - 1 of a tabulated kernel (node values v) at y, with the lane's tails."""
        j0, w0, j1, w1 = s.weights(y)
        out = w0 * v[j0]
        m = j1 >= 0
        out[m] += w1[m] * v[j1[m]]
        return out.reshape(np.shape(y))


# ------------------------------------------------------------------ response coefficients
class SunQuad:
    """KT7 quadrature of the engine (nr 20000 in ln r on [1e-7, 1e5], 200 GL in M), stored once."""

    def __init__(s, nr=20000, nm=200, rmin=1e-7, rmax=1e5):
        u = np.linspace(math.log(rmin), math.log(rmax), nr); r = np.exp(u)
        tw = np.full(nr, u[1] - u[0]); tw[0] *= 0.5; tw[-1] *= 0.5          # np.trapz weights in u
        mu, w = np.polynomial.legendre.leggauss(nm)
        s.g = (1.0 / r ** 2)[:, None]; s.M = mu[None, :]
        s.rw = (tw / r)[:, None] * w[None, :]


def resp_q(grid, yNe, SQ):
    """q (engine units) = sum_j v_j qv_j."""
    y = np.sqrt(yNe * yNe + SQ.g * SQ.g + 2 * yNe * SQ.g * SQ.M)
    W = 1.5 * SQ.rw * (yNe * (3 * SQ.M - 5 * SQ.M ** 3) + SQ.g * (1 - 3 * SQ.M * SQ.M))
    return grid.accumulate(y, W)


_MU96, _W96 = np.polynomial.legendre.leggauss(96)


def resp_mono(grid, yNe, x):
    """CW1 l = 0 coefficient a_0(x) = 0.5 sum_mu w (nu(|g|) - 1) g_r (a0 units); external term sums to zero."""
    X = np.atleast_1d(np.asarray(x, float))[:, None]; M = _MU96[None, :]
    gfr = -X ** -2.0 + yNe * M; gft = -yNe * np.sqrt(1 - M ** 2)
    gm = np.sqrt(gfr ** 2 + gft ** 2)
    return grid.accumulate(gm, 0.5 * _W96[None, :] * gfr * np.ones_like(gm))


def resp_force_ratio_mean(grid, yNe, x, chunk=20000):
    """mean over points x of (gamma_avg - 1) = - x^2 a_0(x), as a vector over nodes."""
    x = np.asarray(x, float); out = np.zeros(grid.n)
    M = _MU96[None, :]; ST = np.sqrt(1 - M ** 2)
    for i in range(0, x.size, chunk):
        X = x[i:i + chunk][:, None]
        gfr = -X ** -2.0 + yNe * M; gft = -yNe * ST
        gm = np.sqrt(gfr ** 2 + gft ** 2)
        out += grid.accumulate(gm, -(X ** 2) * 0.5 * _W96[None, :] * gfr)
    return out / x.size


def gamma_avg_table(grid, v, yNe, x):
    """(gamma_avg - 1) at each x for a tabulated kernel, by the same local formula."""
    X = np.asarray(x, float)[:, None]; M = _MU96[None, :]
    gfr = -X ** -2.0 + yNe * M; gft = -yNe * np.sqrt(1 - M ** 2)
    gm = np.sqrt(gfr ** 2 + gft ** 2)
    return -(X[:, 0] ** 2) * (0.5 * (grid.eval_table(v, gm) * gfr) @ _W96)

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


# ------------------------------------------------------------------ D3: exact band integration over s = |g_N|
_GLX, _GLW = np.polynomial.legendre.leggauss(8)


def band_accumulate(grid, g, yNe, sign, poly, outer):
    """sum_i outer_i * int_{-1}^{1} (nu(s) - 1) poly_i(M) dM as a vector over nodes, with s^2 = g_i^2 + yNe^2 + sign 2 yNe g_i M.
    Each hat is integrated exactly over its segment in ln s intersected with the band [|g - yNe|, g + yNe].
    poly(M, mask) returns the polynomial values for the points in mask (M has the masked shape x 8)."""
    g = np.asarray(g, float).ravel(); outer = np.asarray(outer, float).ravel()
    L0, D, n = grid.ln[0], grid.d, grid.n
    tlo = np.log(np.maximum(np.abs(g - yNe), 1e-300)); thi = np.log(g + yNe)
    jlo = np.floor((tlo - L0) / D).astype(np.int64); jhi = np.floor((thi - L0) / D).astype(np.int64)
    jlo = np.clip(jlo, -1, n); jhi = np.clip(jhi, -1, n)
    out = np.zeros(n)
    beta = 2.0 * yNe * g; alpha = g * g + yNe * yNe
    for o in range(int((jhi - jlo).max()) + 1):
        j = jlo + o
        m = (j <= jhi) & (j <= n - 1)
        if not m.any():
            continue
        jj = j[m]
        a_seg = np.where(jj == -1, L0 - 60.0, L0 + jj * D); b_seg = L0 + (jj + 1) * D
        a = np.maximum(a_seg, tlo[m]); b = np.minimum(b_seg, thi[m])
        ok = b > a
        if not ok.any():
            continue
        idx = np.nonzero(m)[0][ok]; jj = jj[ok]; a = a[ok]; b = b[ok]
        t = 0.5 * (a + b)[:, None] + 0.5 * (b - a)[:, None] * _GLX[None, :]
        w = 0.5 * (b - a)[:, None] * _GLW[None, :]
        s2 = np.exp(2 * t)
        M = sign * (s2 - alpha[idx][:, None]) / beta[idx][:, None]
        jac = 2 * s2 / beta[idx][:, None]                      # |dM/dt| = 2 s^2 / (2 yNe g)
        base = poly(np.clip(M, -1, 1), idx) * jac * w * outer[idx][:, None]
        Lj = L0 + jj[:, None] * D
        tail = jj == -1; top = jj == n - 1; mid = ~(tail | top)
        if tail.any():
            out[0] += np.sum(base[tail] * np.exp(-0.5 * (t[tail] - L0)))
        if top.any():
            out[n - 1] += np.sum(base[top] * (1 - (t[top] - Lj[top]) / D))
        if mid.any():
            f = (t[mid] - Lj[mid]) / D
            out += np.bincount(jj[mid], weights=np.sum(base[mid] * (1 - f), 1), minlength=n)
            out += np.bincount(jj[mid] + 1, weights=np.sum(base[mid] * f, 1), minlength=n)
    return out


class SunGrid:
    """the engine's outer grid (nr 20000 in ln r on [1e-7, 1e5], trapezoid)"""

    def __init__(s, nr=20000, rmin=1e-7, rmax=1e5):
        u = np.linspace(math.log(rmin), math.log(rmax), nr); r = np.exp(u)
        tw = np.full(nr, u[1] - u[0]); tw[0] *= 0.5; tw[-1] *= 0.5
        s.g = 1.0 / r ** 2; s.ow = tw / r


def resp_q_band(grid, yNe, SG):
    """KT7 q = 1.5 int du / r int dM (nu - 1) [yNe (3M - 5M^3) + g (1 - 3M^2)], M from y^2 = yNe^2 + g^2 + 2 yNe g M."""
    g = SG.g
    poly = lambda M, idx: yNe * (3 * M - 5 * M ** 3) + g[idx][:, None] * (1 - 3 * M * M)
    return 1.5 * band_accumulate(grid, g, yNe, +1.0, poly, SG.ow)


def resp_mono_band(grid, yNe, x):
    """CW1 l = 0: 0.5 int dM (nu - 1) (-g + yNe M), |g_N|^2 = g^2 + yNe^2 - 2 g yNe M, g = x^-2."""
    g = np.atleast_1d(np.asarray(x, float)) ** -2.0
    poly = lambda M, idx: -g[idx][:, None] + yNe * M
    return band_accumulate(grid, g, yNe, -1.0, poly, 0.5 * np.ones_like(g))


def resp_ratio_band(grid, yNe, x):
    """mean over x of (gamma_avg - 1) = - x^2 x monopole(x)."""
    x = np.asarray(x, float); g = x ** -2.0
    poly = lambda M, idx: -g[idx][:, None] + yNe * M
    return band_accumulate(grid, g, yNe, -1.0, poly, -0.5 * x ** 2) / x.size


def _K_sun(s, yNe, glo=1e-10, ghi=1e14, npan=60):
    """K(s) with q = int ds K(s) (nu(s) - 1): K = (0.75 s / yNe) int g^-1/2 P(M) d ln g over the band of g that reaches s,
    P = yNe (3M - 5M^3) + g (1 - 3M^2), M = (s^2 - yNe^2 - g^2) / (2 yNe g); g in [1e-10, 1e14] as the engine's r range."""
    s = np.atleast_1d(np.asarray(s, float))
    a = np.log(np.maximum(np.maximum(np.abs(s - yNe), glo), 1e-300)); b = np.log(np.minimum(s + yNe, ghi))
    out = np.zeros_like(s)
    ok = b > a
    if not ok.any():
        return out
    a, b, ss = a[ok], b[ok], s[ok]
    e = np.linspace(0, 1, npan + 1)
    tot = np.zeros_like(ss)
    for p in range(npan):
        lo = a + (b - a) * e[p]; hi = a + (b - a) * e[p + 1]
        t = 0.5 * (lo + hi)[:, None] + 0.5 * (hi - lo)[:, None] * _GLX[None, :]
        w = 0.5 * (hi - lo)[:, None] * _GLW[None, :]
        g = np.exp(t)
        M = np.clip((ss[:, None] ** 2 - yNe * yNe - g * g) / (2 * yNe * g), -1, 1)
        P = yNe * (3 * M - 5 * M ** 3) + g * (1 - 3 * M * M)
        tot += np.sum(w * g ** -0.5 * P, 1)
    out[ok] = 0.75 * ss / yNe * tot
    return out


def resp_q_swap(grid, yNe):
    """the KT7 q per hat with the order of integration swapped (outer s = |g_N|, inner g), DEPARTURES D3."""
    L0, D, n = grid.ln[0], grid.d, grid.n
    out = np.zeros(n)
    # interior segments; the segment holding s = yNe (K ~ |s - yNe|^-1/2) is split there and integrated in tau,
    # t = ln yNe +- tau^2, with 4 panels x 8 nodes on each side
    ly = math.log(yNe)
    for jseg in range(n - 1):
        a = L0 + jseg * D; b = a + D
        if a < ly < b:
            pieces = []
            for lo, hi, sg in ((ly, a, -1.0), (ly, b, 1.0)):
                T = math.sqrt(abs(hi - lo)); e = np.linspace(0, T, 5)
                for p in range(4):
                    tau = 0.5 * (e[p] + e[p + 1]) + 0.5 * (e[p + 1] - e[p]) * _GLX
                    ww = 0.5 * (e[p + 1] - e[p]) * _GLW * 2 * tau
                    pieces.append((ly + sg * tau ** 2, ww))
            t = np.concatenate([q[0] for q in pieces]); w = np.concatenate([q[1] for q in pieces])
        else:
            t = 0.5 * (a + b) + 0.5 * D * _GLX; w = 0.5 * D * _GLW
        s = np.exp(t); Kv = K_sun(s, yNe) * s * w
        f = (t - a) / D
        out[jseg] += np.sum(Kv * (1 - f)); out[jseg + 1] += np.sum(Kv * f)
    # top tail
    t = L0 + (n - 1) * D + 0.5 * D * (1 + _GLX); s = np.exp(t)
    out[-1] += np.sum(K_sun(s, yNe) * s * 0.5 * D * _GLW * (1 - (t - (L0 + (n - 1) * D)) / D))
    # bottom tail, 40 e-folds below y_0 in 20 panels
    for p in range(20):
        lo, hi = L0 - 40 + 2 * p, L0 - 38 + 2 * p
        t = 0.5 * (lo + hi) + 0.5 * (hi - lo) * _GLX; s = np.exp(t)
        out[0] += np.sum(K_sun(s, yNe) * s * 0.5 * (hi - lo) * _GLW * np.exp(-0.5 * (t - L0)))
    return out


_GM32, _GW32 = np.polynomial.legendre.leggauss(32)


def _K_sun_M(s, yNe):
    """K(s) for s > 2 yNe with M as the inner variable: g = -yNe M + R, R = sqrt(s^2 - yNe^2 (1 - M^2)),
    |dg / dM| = yNe g / R, K = 0.75 s int_{-1}^{1} g^-1/2 P / R dM (no cancellation in M; GL in M is exact for the
    polynomial part)."""
    s = np.atleast_1d(np.asarray(s, float))[:, None]; M = _GM32[None, :]
    R = np.sqrt(s * s - yNe * yNe * (1 - M * M)); g = -yNe * M + R
    P = yNe * (3 * M - 5 * M ** 3) + g * (1 - 3 * M * M)
    return 0.75 * s[:, 0] * np.sum(_GW32[None, :] * g ** -0.5 * P / R, 1)


S_CONT = 1e5


def K_sun(s, yNe):
    """above s = 1e5 the inner integral loses precision in floating point; K is continued as K(1e5) (s / 1e5)^-3/2, its
    asymptotic power (checked between 1e3 and 1e5)."""
    s = np.atleast_1d(np.asarray(s, float)); out = np.empty_like(s)
    big = s > 2 * yNe
    out[big] = _K_sun_M(np.minimum(s[big], S_CONT), yNe) * (np.maximum(s[big], S_CONT) / S_CONT) ** -1.5
    if (~big).any():
        out[~big] = _K_sun(s[~big], yNe)
    return out

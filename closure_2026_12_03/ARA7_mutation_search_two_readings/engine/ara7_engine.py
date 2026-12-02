#!/usr/bin/env python3
"""ARA7 engine -- a calibrated mutation search over concrete equation sets, with the two DR4 readings side by side.

The registered Gaia DR4 wide-binary label is UNDECIDED on both footings: G15 reads NOT DECIDED for every draw. Readings (a')
and (b) are POST HOC lines beside the gates, never gates. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays
ADOPTED. Adopts nothing. Contract: ../FROZEN_CRITERIA.md (7bf1fc2897) and ../DEPARTURES.md (D1: reading (a) -> (a')).

Usage (from this folder):
  OMP_NUM_THREADS=1 nice -n 10 python3 -B ara7_engine.py calibrate      # the eight cases of section 4 + tool checks; exit 1 on a miss
  OMP_NUM_THREADS=1 nice -n 10 python3 -B ara7_engine.py run            # calibration first, then every draw (refuses if calibration fails)
  ARA7_TWIN=H0 ... ara7_engine.py calibrate    # planted twin: clock inertia read as (x mu)' in place of (x (1 - mu))'; must miss
  ARA7_TWIN=G3 ... ara7_engine.py calibrate    # planted twin: the v3s hedgehog length read 10x too short; must miss
Needs ara7_bt1_masks.npz / .json (python3 ara7_bt1_masks.py) for reading (a').

Tools imported READ-ONLY (never edited, nothing written into their folders):
  ARA2 q2_aqual_new.py        one-field AQUAL Q2 solver (Grid, solve, quadrupole, q2_si)
  famE e3_q2_2d.py            2-D AQUAL solve used for the AQUAL boost tables (the kernel is swapped in memory only)
  famE e4_wb_gamma.py         the frozen G2 estimator (one_seed, f_tm_table, make_interp, boost_table, cat_geometry, rb_pred, chi2s)
  ARA5 ara5.py (above K0)     CW1's QUMOND multipole solver (copied below into FiltSolver with one change: the phantom's source
                              field is the mass smoothed over xi; xi = 0 is CW1's solver, checked equal to ARA5's to 1e-12)
  ARA3a ara3a_q2.py           isotropic split-field Q2 and planetary tail (kernel swapped in memory only)
  ARA6 ara6.py lines 172-190  v3s Route F monopole transfer (copied, cited)
Quoted (path:line in RESULT.md): G6 rows, D10 L*_95 per cell, family N, family A, CT2 step 1, C6 hedgehog, KT16/KT17/CZ3.
"""
import contextlib
import csv
import io
import json
import math
import os
import sys
import time

import numpy as np
from scipy.special import erf
from scipy.integrate import quad
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
C3 = os.path.join(ROOT, "closure_2026_12_03")
TWIN = os.environ.get("ARA7_TWIN", "")
MODE = sys.argv[1] if len(sys.argv) > 1 else "calibrate"
OUTP = []


def P(s=""):
    print(s, flush=True)
    OUTP.append(s)


# ------------------------------------------------------------------ read-only imports
sys.path.insert(0, os.path.join(C3, "ARA2_bare_law_relativistic_action"))
import q2_aqual_new as A2  # noqa: E402
sys.path.pop(0)
sys.path.insert(0, os.path.join(C3, "ARA3_action_search_all_gates/famE_distance_screening"))
import e3_q2_2d as Q  # noqa: E402
import e4_wb_gamma as E4  # noqa: E402
sys.path.pop(0)
sys.path.insert(0, os.path.join(C3, "ARA3_isotropic_external_field"))
import ara3a_q2 as AI  # noqa: E402
sys.path.pop(0)
wbp = E4.wbp
_A5 = os.path.join(C3, "ARA5_dr4_shape_test/ara5.py")
A5 = {"__file__": _A5, "__name__": "ara5_ns"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(open(_A5).read().split("# ================================================================ K0")[0], _A5, "exec"), A5)

G_SI, MSUN_SI = A2.G_SI, A2.M_SUN
GM_SUN = A2.GM_SUN
AU = 1.495978707e11
PC = 3.0857e16
A0G1 = dict(A2.A0)                       # ARA2's a0 (G1, G3, G6 lengths)
A0G2 = {"canonical": wbp.A0_CAN, "alt": wbp.A0_ALT}   # the frozen estimator's a0 (G2, readings)
GEXT = 1.778e-10
PARK = 5.2e-27
B_MARS, B_SAT = 1.4e-15, 7.0e-15
R_MARS, R_SAT = 1.5237 * AU, 9.5826 * AU
FOOT = ("canonical", "alt")
BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}
RM_SUN = {f: math.sqrt(GM_SUN / a) for f, a in A0G1.items()}       # metres
CHECKS = []


def check(label, ok, detail=""):
    CHECKS.append((label, bool(ok), detail))
    P(f"  [{'PASS' if ok else 'FAIL'}] {label}  {detail}")


# ------------------------------------------------------------------ T1 kernels (QUMOND nu, AQUAL mu)
def _nm1_rar(y):
    s = np.sqrt(np.maximum(np.asarray(y, float), 1e-300)); return np.exp(-s) / (-np.expm1(-s))


def _nm1_simple(y):
    y = np.maximum(np.asarray(y, float), 1e-300); return (1 / y) / (np.sqrt(0.25 + 1 / y) + 0.5)


def _nm1_mun(n):
    def f(y):
        t = np.maximum(np.asarray(y, float), 1e-300) ** (-n)
        with np.errstate(over="ignore"):
            inner = np.where(t > 1e100, np.sqrt(np.minimum(t, 1e300)) , 2 * t / (np.sqrt(1 + 4 * np.minimum(t, 1e300)) + 1))
        return np.expm1(np.log1p(inner) / n)
    return f


def _nm1_beta(b):
    def f(y):
        y = np.maximum(np.asarray(y, float), 1e-300); return np.expm1(np.log1p(np.minimum(y ** (-b), 1e300)) / (2 * b))
    return f


class Kernel:
    def __init__(s, name, nm1, mu_closed=None):
        s.name, s.nm1, s._mu = name, nm1, mu_closed
        yy = np.logspace(-16, 16, 64001)
        s._ly, s._lx = np.log(yy), np.log(yy * (1 + nm1(yy)))

    def nu(s, y):
        return 1.0 + s.nm1(y)

    def yN_of_x(s, x):
        return np.exp(np.interp(np.log(np.asarray(x, float)), s._lx, s._ly))

    def mu(s, x):
        x = np.asarray(x, float)
        if s._mu is not None:
            return s._mu(x)
        return s.yN_of_x(np.maximum(x, 1e-300)) / np.maximum(x, 1e-300)

    def yNe(s, eta):
        return brentq(lambda y: y * float(s.nu(np.array([y]))[0]) - eta, 1e-12, eta + 1e-9, xtol=1e-15, rtol=1e-14)


KER = {
    "nu_RAR": Kernel("nu_RAR", _nm1_rar, A2.mu_of_x),
    "simple": Kernel("simple", _nm1_simple, A2.mu_simple),
    "mu_2": Kernel("mu_2", _nm1_mun(2), lambda x: x / (1 + x ** 2) ** 0.5),
    "mu_3": Kernel("mu_3", _nm1_mun(3), lambda x: x / (1 + x ** 3) ** (1 / 3)),
    "mu_4": Kernel("mu_4", _nm1_mun(4), lambda x: x / (1 + x ** 4) ** 0.25),
    "mu_5": Kernel("mu_5", _nm1_mun(5), lambda x: x / (1 + x ** 5) ** 0.2),
    "mu_10": Kernel("mu_10", _nm1_mun(10), lambda x: x / (1 + np.minimum(x, 1e30) ** 10) ** 0.1),
    "beta_2.5": Kernel("beta_2.5", _nm1_beta(2.5), None),
}


# ------------------------------------------------------------------ H0: clock inertia (yq)' >= 0, q = 1 - mu (CFG188 H2 / C3)
def gate_H0(k):
    x = np.logspace(-8, 6, 40001)
    mu = k.mu(x)
    q = mu if TWIN == "H0" else 1.0 - mu
    h = x * q
    d = np.diff(h)
    worst = float(d.min() / max(np.abs(h).max(), 1e-300))
    ok = worst >= -1e-9
    xpk = float(x[np.argmax(h)]) if not ok else float("nan")
    return ("PASSES" if ok else "FAILS"), (f"(xq)' >= 0 on 1e-8..1e6" if ok else f"x q(x) peaks at x = {xpk:.3g}, then falls (worst step {worst:.1e})")


# ------------------------------------------------------------------ G1 one-field AQUAL: ARA2's solver with the kernel's mu
_G1A = {}


def g1_aqual(k, foot):
    key = (k.name, foot)
    if key not in _G1A:
        Gd = A2.Grid()
        u, it, du, mu_e, L_e = A2.solve(Gd, k.mu, GEXT / A0G1[foot])
        qzz, sp = A2.quadrupole(Gd, u)
        _G1A[key] = (A2.q2_si(abs(qzz), A0G1[foot]), abs(qzz), it, du)
    return _G1A[key]


# ------------------------------------------------------------------ QUMOND with the phantom sourced by the mass smoothed over xi
def frac_gauss(x, xi):
    """Gaussian (std xi) enclosed-mass fraction of a smoothed point mass (KT16's gh times r^2)."""
    x = np.asarray(x, float)
    if xi <= 0:
        return np.ones_like(x)
    z = x / xi
    small = z < 1e-3
    out = np.empty_like(z)
    out[~small] = erf(z[~small] / math.sqrt(2)) - math.sqrt(2 / math.pi) * z[~small] * np.exp(-z[~small] ** 2 / 2)
    out[small] = math.sqrt(2 / math.pi) / 3 * z[small] ** 3
    return out


def q_kt7(k, yNe, xi, nr=20000, nm=200, rmin=1e-7, rmax=1e5):
    """KT7/KT16 integral for the QUMOND tidal coefficient q_zz (units a0 / r_M), kernel and filter as parameters."""
    u = np.linspace(math.log(rmin), math.log(rmax), nr); r = np.exp(u)
    mu, w = np.polynomial.legendre.leggauss(nm)
    g = (frac_gauss(r, xi) / r ** 2)[:, None]; M = mu[None, :]
    A = k.nm1(np.sqrt(yNe * yNe + g * g + 2 * yNe * g * M))
    f = (A * (yNe * (3 * M - 5 * M ** 3) + g * (1 - 3 * M * M))) @ w
    return 1.5 * float(np.trapz(f / r, u))


class FiltSolver:
    """CW1's QUMOND multipole solver (ARA5 ara5.py lines 85-122, verbatim) with ONE change: the source field in the phantom is
    -frac(x; xi) x^-2 (the mass smoothed over xi, KT16/KT17's filtered QUMOND); xi = 0 is CW1's solver."""

    def __init__(s, eta, nu, xi=0.0, L=64, nmu=96, per_dec=200, xmin=1e-7, xmax=1e5):
        legendre, CubicSpline = A5["legendre"], A5["CubicSpline"]
        s.eta, s.L = eta, L
        s.u = np.linspace(math.log(xmin), math.log(xmax), int(round(per_dec * math.log10(xmax / xmin))) + 1); s.du = s.u[1] - s.u[0]; s.x = np.exp(s.u)
        s.mu, s.w = np.polynomial.legendre.leggauss(nmu); s.st = np.sqrt(1 - s.mu ** 2); s.Pl, s.dP = legendre(L, s.mu)
        X, M = s.x[:, None], s.mu[None, :]; ST = s.st[None, :]
        f = frac_gauss(s.x, xi)[:, None] * np.ones_like(X * M)
        gfr = -X ** -2.0 * f + eta * M; gft = -eta * ST * np.ones_like(X); gm = np.sqrt(gfr ** 2 + gft ** 2); nue = float(nu(eta)); nf = nu(gm)
        Fr = (nf - 1) * gfr - (nue - 1) * eta * M; Ft = -(nf - nue) * eta * ST * np.ones_like(X)
        l = np.arange(L + 1)[None, :]
        with np.errstate(all="ignore"):
            s.a = (Fr * s.w[None, :]) @ s.Pl.T * (2 * l + 1) / 2
            bb = (Ft * s.w[None, :] * (-ST)) @ s.dP.T
        s.b = np.zeros_like(s.a); s.b[:, 1:] = bb[:, 1:] * (2 * l[:, 1:] + 1) / (2 * l[:, 1:] * (l[:, 1:] + 1))
        assert np.all(np.isfinite(s.a)) and np.all(np.isfinite(s.b)), "non-finite multipole coefficients"
        c = s.a + (l + 1) * s.b; d = s.a - l * s.b; n = s.x.size; lv = np.arange(L + 1)
        A = np.zeros_like(c); B = np.zeros_like(d); q = math.exp(-s.du); qa = q ** (lv + 2); qb = q ** (lv - 1.0)
        A[0] = c[0] / (lv + 2)
        for i in range(n - 1): A[i + 1] = qa * A[i] + 0.5 * s.du * (qa * c[i] + c[i + 1])
        B[-1] = d[-1] / (lv + 1)
        for i in range(n - 2, -1, -1): B[i] = qb * B[i + 1] + 0.5 * s.du * (d[i] + qb * d[i + 1])
        s.gr = s.a - (lv * (lv + 1) / (2 * lv + 1))[None, :] * (A + B)
        s.gself = float(s.gr[0, 1]) if L >= 1 else 0.0
        s.spl = CubicSpline(s.u, s.gr * s.x[:, None] ** 2, axis=0); s.spl0 = CubicSpline(s.u, s.a[:, 0] * s.x ** 2)

    gamma = A5["Solver"].gamma
    table = A5["Solver"].table

    def mono(s, x):
        return float(np.interp(math.log(x), s.u, s.gr[:, 0]))

    def q2_route2(s, x):
        return 1.5 * abs(float(np.interp(math.log(x), s.u, s.gr[:, 2]))) / x


_FS = {}


def fsolver(k, foot, xi_rM, a0dict=A0G1):
    key = (k.name, foot, round(xi_rM, 12), a0dict is A0G2)
    if key not in _FS:
        eta = GEXT / a0dict[foot] if a0dict is A0G1 else wbp.GEXT_PHYS / a0dict[foot]
        _FS[key] = FiltSolver(k.yNe(eta), k.nu, xi_rM)
    return _FS[key]


_G1Q = {}


def g1_qumond(k, foot, xi_rM):
    key = (k.name, foot, round(xi_rM, 12))
    if key not in _G1Q:
        a0 = A0G1[foot]
        q = abs(q_kt7(k, k.yNe(GEXT / a0), xi_rM))
        _G1Q[key] = 1.5 * q * a0 ** 1.5 / math.sqrt(GM_SUN)
    return _G1Q[key]


def g3_qumond(k, foot, xi_rM, Q2):
    """monopole tail (filtered QUMOND, CW1 multipoles l = 0) and the quadrupole's radial tide (2/3) Q2 r at Mars and Saturn."""
    a0 = A0G1[foot]; s = fsolver(k, foot, xi_rM)
    out = {}
    for nm, R, bnd in (("Mars", R_MARS, B_MARS), ("Saturn", R_SAT, B_SAT)):
        m = abs(s.mono(R / RM_SUN[foot])) * a0
        t = (2.0 / 3.0) * Q2 * R
        out[nm] = (m, t, bnd)
    return out


# ------------------------------------------------------------------ isotropic split field (family A's QUMOND A-iii), kernel swapped in memory
_G1I = {}


def g1_iso(k, foot, ell_pc):
    key = (k.name, foot, round(ell_pc, 9))
    if key not in _G1I:
        sv_nm1, sv_y = AI.nu_m1, AI.y_of_x
        try:
            AI.nu_m1 = k.nm1
            AI.y_of_x = lambda x: float(k.yN_of_x(x))
            r = AI.solve(foot, ell_pc, 1, "M1")
        finally:
            AI.nu_m1, AI.y_of_x = sv_nm1, sv_y
        _G1I[key] = (abs(r["Q2"]), abs(r["g0_mars"]), abs(r["g0_sat"]))
    return _G1I[key]


# ------------------------------------------------------------------ v3s Route F monopole transfer (ara6.py lines 172-190, copied)
def chi_c6(kap, c, xe):
    m = (1 - c * c) / (1 + xe) + c * c / (1 + xe) ** 2
    return m / (1 - m + kap ** 2 * m / 2)


def routeF_radial(GM, L, xe, r, nc=48, kmul=400.0, nk=200000):
    rho = r / L
    cg, cw = np.polynomial.legendre.leggauss(nc)
    K = kmul / rho
    lk = np.linspace(np.log(1e-6), np.log(K), nk); k = np.exp(lk)
    c0 = np.concatenate([0.5 * (chi_c6(kk[:, None], cg[None, :], xe) * cw).sum(1) for kk in np.array_split(k, 20)])
    z = k * rho
    j1 = np.where(z < 1e-3, z / 3 - z ** 3 / 30, np.sin(z) / z ** 2 - np.cos(z) / z)
    head = np.trapz(k * k * j1 * c0, lk)
    a = K * rho
    t1 = quad(lambda zz: 1 / zz ** 3, a, np.inf, weight="sin", wvar=1.0)[0]
    t2 = quad(lambda zz: 1 / zz ** 2, a, np.inf, weight="cos", wvar=1.0)[0]
    return 2 * GM / (np.pi * L ** 2) * (head + 2 * (t1 - t2))


_RF = {}


def routeF_T(foot):
    """transfer T(rho) = (gamma_r - 1)(rho) / c0lin, rho = r / Lstar (monopole, linear response, as CQ2 / ARA6)."""
    if foot not in _RF:
        xe = wbp.GEXT_PHYS / A0G2[foot]
        cg_, cw_ = np.polynomial.legendre.leggauss(64); m_ = (1 - cg_ ** 2) / (1 + xe) + cg_ ** 2 / (1 + xe) ** 2
        c0lin = float(0.5 * np.sum(m_ / (1 - m_) * cw_))
        rho = np.exp(np.linspace(np.log(1e-4), np.log(400.0), 60))
        g = np.array([routeF_radial(1.0, 1.0, xe, r) * r * r for r in rho])
        _RF[foot] = (np.log(rho), np.clip(g / c0lin, 0, None), c0lin)
    return _RF[foot]


def T_v3s(foot, rho):
    lr, T, _ = routeF_T(foot)
    return np.interp(np.log(np.clip(rho, 1e-4, 400.0)), lr, T, left=0.0, right=1.0)


# ------------------------------------------------------------------ G6 inputs (quoted)
# per-cell dchi2 (P1 lo/mid/hi, P2 lo/mid/hi, P3 lo/mid/hi): gateG6_outer_globulars/g6_arm_a_globulars.out lines 52-69 (D10 AQUAL,
# simple mu) and 89-106 (Arm A, mu_2, mu_10)
G6Q = {
    "canonical": {"nu_RAR": [20.79, 19.16, 16.14, 9.02, 7.53, 4.83, 11.32, 9.65, 6.59],
                  "simple": [20.93, 19.31, 16.30, 9.07, 7.58, 4.89, 11.42, 9.75, 6.70],
                  "mu_2": [18.23, 16.50, 13.26, 7.92, 6.45, 3.86, 9.51, 7.84, 4.86],
                  "mu_10": [17.64, 15.89, 12.59, 8.05, 6.57, 3.98, 9.26, 7.58, 4.59]},
    "alt": {"nu_RAR": [22.66, 21.00, 18.26, 10.57, 8.88, 6.12, 13.15, 11.32, 8.24],
            "simple": [22.80, 21.14, 18.41, 10.63, 8.94, 6.19, 13.25, 11.42, 8.34],
            "mu_2": [20.09, 18.32, 15.34, 9.23, 7.55, 4.86, 11.12, 9.28, 6.24],
            "mu_10": [19.34, 17.56, 14.53, 9.15, 7.46, 4.78, 10.68, 8.84, 5.79]},
}
L95 = {"canonical": [22.67, 21.68, 19.76, 6.90, 5.73, 2.93, 9.64, 8.41, 5.76],
       "alt": [23.80, 22.85, 21.21, 7.72, 6.58, 4.40, 10.64, 9.55, 7.37]}          # g6_arm_a_globulars.out lines 52-69
# D10 clusters (d10_native_lstar.out lines 4-7): L_V, Plummer a = r_h,l, R_bin; mass at the SPS prior's centre Ups 1.6
GCL = {"Pal 4": (1.838e4, 15.88, 13.13), "Pal 14": (1.156e4, 27.63, 27.51), "NGC 2419": (5.021e5, 19.76, 19.76)}
UPS_P1 = 1.6


def g6_row_word(cells):
    nex = sum(1 for v in cells if v > 3.84)
    return ("FAILS" if nex >= 5 else "PASSES"), nex


def g6_unscreened(kname, foot):
    if kname in G6Q[foot]:
        w, nex = g6_row_word(G6Q[foot][kname])
        return w, f"{nex}/9 cells excluded (quoted, G6 lane / D10)", "QUOTED"
    lo = [min(a, b) for a, b in zip(G6Q[foot]["mu_2"], G6Q[foot]["mu_10"])]
    w, nex = g6_row_word(lo)
    return w, f"BRACKETED between mu_2 and mu_10 (both quoted 9/9; cellwise minimum excluded in {nex}/9)", "BRACKETED"


def smoothed_plummer_frac(a, R, xi, M=1.0):
    """M_s(<R)/M(<R) for a Plummer sphere (scale a) whose mass is smoothed by a 3-D Gaussian of std xi."""
    if xi <= 0:
        return 1.0
    rp = np.geomspace(1e-4 * a, 1e3 * a, 6000)
    dm = 3 * rp ** 2 / a ** 3 * (1 + rp ** 2 / a ** 2) ** -2.5
    s2 = math.sqrt(2) * xi
    Pin = 0.5 * (erf((R - rp) / s2) + erf((R + rp) / s2)) - (xi / (rp * math.sqrt(2 * math.pi))) * (
        np.exp(-(R - rp) ** 2 / (2 * xi ** 2)) - np.exp(-(R + rp) ** 2 / (2 * xi ** 2)))
    Ms = np.trapz(dm * Pin, rp)
    Mr = R ** 3 / (R ** 2 + a ** 2) ** 1.5
    return float(Ms / Mr)


# ------------------------------------------------------------------ G2: the frozen estimator (e4's one_seed) with the draw's boost
GEO = None
_TAB_A = {}
_FTM = {}


def armA_table(foot):
    if foot not in _TAB_A:
        _TAB_A[foot] = E4.boost_table(foot)
    return _TAB_A[foot]


def aqual_table(k, foot):
    """e4.boost_table's construction with the kernel's AQUAL mu swapped into e3's solver in memory (restored after)."""
    if k.name == "nu_RAR":
        return armA_table(foot)
    sv_mu, sv_y = Q.mu_of_x, Q.y_N_of_eta
    try:
        Q.mu_of_x = k.mu
        Q.y_N_of_eta = k.yNe
        a0 = A0G2[foot]; eta = wbp.GEXT_PHYS / a0
        Gd = Q.Grid(rin=2e-4, rout=1000.0, ns=400, nt=64, lmax=20)
        with np.errstate(all="ignore"):
            phi, it, du, yNe = Q.solve(Gd, Q.mu_of_x, eta)
    finally:
        Q.mu_of_x, Q.y_N_of_eta = sv_mu, sv_y
    dphi_dr = np.gradient(phi, Gd.s, axis=0) / Gd.r[:, None]
    r, c = Gd.r[:, None], Gd.c[None, :]
    Br = r ** 2 * (1.0 / r ** 2 + (eta - yNe) * c + dphi_dr)
    return {"ly": np.log10(1.0 / Gd.r ** 2)[::-1], "th": Gd.t.copy(), "Br": Br[::-1], "iterations": it, "change": du}


def ftm_for(k):
    if k.name == "nu_RAR" and k.name not in _FTM:
        _FTM[k.name] = E4.f_tm_table()
    if k.name not in _FTM:
        sv_nu, sv_d = E4.nu, E4.dnu_dy
        try:
            E4.nu = k.nu
            E4.dnu_dy = lambda y: (k.nu(np.asarray(y, float) * (1 + 1e-5)) - k.nu(np.asarray(y, float) * (1 - 1e-5))) / (2e-5 * np.asarray(y, float))
            _FTM[k.name] = E4.f_tm_table()
        finally:
            E4.nu, E4.dnu_dy = sv_nu, sv_d
    return _FTM[k.name]


def qumond_itp(k, foot, xi_rM):
    s = fsolver(k, foot, xi_rM, A0G2)
    tx, tm, T = s.table()
    def itp(ly, th):
        return A5["interp2"](tx, tm, T, 10 ** (-0.5 * np.asarray(ly)), np.cos(th))
    return itp


XI_GRID = np.geomspace(0.03, 30.0, 25)


def filtered_B(k, foot, L0_m, p):
    """B(y, theta, M) for filtered QUMOND with xi = L0 (M/Msun)^p: interpolation in log(xi / r_M(M)) between tables on XI_GRID."""
    rM1 = math.sqrt(wbp.G * wbp.MSUN / A0G2[foot])
    itps = {}

    def get(i):
        if i not in itps:
            itps[i] = qumond_itp(k, foot, float(XI_GRID[i]))
        return itps[i]

    def B(ly, th, Msun):
        xr = (L0_m / rM1) * np.asarray(Msun, float) ** (p - 0.5)
        lx = np.log(np.clip(xr, XI_GRID[0], XI_GRID[-1]))
        g = np.log(XI_GRID)
        j = np.clip(np.searchsorted(g, lx) - 1, 0, len(g) - 2)
        f = (lx - g[j]) / (g[j + 1] - g[j])
        out = np.empty_like(np.asarray(ly, float))
        for jj in np.unique(j):
            m = j == jj
            out[m] = (1 - f[m]) * get(jj)(ly[m], th[m]) + f[m] * get(jj + 1)(ly[m], th[m])
        small = xr < XI_GRID[0] * 0.999
        if np.any(small):       # xi below the grid: CW1's unfiltered solver
            out[small] = qumond_itp(k, foot, 0.0)(ly[small], th[small])
        return out
    return B


def make_case(spec, foot):
    """returns (itp, selfT) for e4.one_seed and a catalogue function Bcat(geo) -> B per replica."""
    kind = spec["kind"]; k = KER[spec["kernel"]]
    if kind == "aqual":
        tab = aqual_table(k, foot); itp = E4.make_interp(tab)
        return itp, None, (lambda geo: itp(np.log10(np.maximum(wbp.G * geo["Mt"] / geo["r3"] ** 2 / A0G2[foot], 1e-12)), np.arccos(np.clip(geo["mu"], -1, 1))))
    if kind == "qumond":
        itp = qumond_itp(k, foot, 0.0)
        if spec.get("L0_m") is None:
            return itp, None, (lambda geo: itp(np.log10(np.maximum(wbp.G * geo["Mt"] / geo["r3"] ** 2 / A0G2[foot], 1e-12)), np.arccos(np.clip(geo["mu"], -1, 1))))
        Bf = filtered_B(k, foot, spec["L0_m"], spec["p"])

        def selfT(pop):
            yt = np.maximum(wbp.G * pop['Mt'] * wbp.MSUN / pop['r3d'] ** 2 / A0G2[foot], 1e-12)
            Bu = itp(np.log10(yt), pop['psi']); Bs = Bf(np.log10(yt), pop['psi'], pop['Mt'])
            return np.where(np.abs(Bu - 1) > 1e-12, (Bs - 1) / np.where(np.abs(Bu - 1) > 1e-12, Bu - 1, 1.0), 0.0)

        def bcat(geo):
            yt = np.maximum(wbp.G * geo["Mt"] / geo["r3"] ** 2 / A0G2[foot], 1e-12)
            return Bf(np.log10(yt), np.arccos(np.clip(geo["mu"], -1, 1)), geo["Mt"] / wbp.MSUN)
        return itp, selfT, bcat
    if kind == "iso":
        yNe = k.yNe(wbp.GEXT_PHYS / A0G2[foot])
        itp = lambda ly, th: k.nu(np.sqrt(10 ** (2 * np.asarray(ly)) + yNe ** 2))
        return itp, None, (lambda geo: itp(np.log10(np.maximum(wbp.G * geo["Mt"] / geo["r3"] ** 2 / A0G2[foot], 1e-12)), None))
    if kind == "v3s":
        tab = aqual_table(k, foot); itp = E4.make_interp(tab)
        L0, p = spec["L0_m"], spec["p"]
        selfT = lambda pop: T_v3s(foot, pop['r3d'] / (L0 * np.asarray(pop['Mt'], float) ** p))
        def bcat(geo):
            yt = np.maximum(wbp.G * geo["Mt"] / geo["r3"] ** 2 / A0G2[foot], 1e-12)
            B = itp(np.log10(yt), np.arccos(np.clip(geo["mu"], -1, 1)))
            return 1 + (B - 1) * T_v3s(foot, geo["r3"] / (L0 * (geo["Mt"] / wbp.MSUN) ** p))
        return itp, selfT, bcat
    if kind == "newton":
        one = lambda ly, th: np.ones_like(np.asarray(ly, float))
        return one, None, (lambda geo: np.ones_like(geo["r3"]))
    raise ValueError(kind)


def g2_run(specs):
    """specs: {name: spec}; all with the same kernel for the f_tm benchmark. Returns {name: {foot: (gt, gc)}}, V1 numbers."""
    kn = {s["kernel"] for s in specs.values()}
    assert len(kn) == 1
    k = KER[kn.pop()]
    F_TM = ftm_for(k)
    res, v1 = {}, {}
    for foot in FOOT:
        cases = {"Arm A": (E4.make_interp(armA_table(foot)), None), "_tabA": armA_table(foot)}
        for nm, sp in specs.items():
            itp, selfT, _ = make_case(sp, foot)
            cases[nm] = (itp, selfT)
        seed = 4242 + (0 if foot == "canonical" else 1)
        with np.errstate(all="ignore"):
            r = E4.one_seed(foot, seed, cases, F_TM if k.name != "nu_RAR" else ftm_for(KER["nu_RAR"]))
        v1[foot] = (r[("Arm A", "totalmass")][0], r[("Arm A", "corrected")][0])
        for nm in specs:
            res.setdefault(nm, {})[foot] = (r[(nm, "totalmass")][0], r[(nm, "corrected")][0])
    return res, v1


def g2_word(gg):
    ok = []
    for foot in FOOT:
        gt, gc = gg[foot]; lo, hi = BAND[foot]
        a, b = min(gt, gc), max(gt, gc)
        ok.append(b >= lo and a <= hi)
    return "PASSES" if all(ok) else "FAILS"


# ------------------------------------------------------------------ readings: (a') DR4BT1 cleanest third, ARA5 pooled chi2, (b)
BT = None


def readings(spec):
    global GEO, BT
    if GEO is None:
        GEO = E4.cat_geometry(E4.CAT4, wbp.G, wbp.MSUN, AU)
        z = np.load(os.path.join(HERE, "ara7_bt1_masks.npz")); BT = dict(json.load(open(os.path.join(HERE, "ara7_bt1_masks.json"))))
        BT.update({k: z[k] for k in ("t1", "cell", "sg_t1", "sg_c")})
        BT["Mpair"] = (GEO["Mt_pair"] / wbp.MSUN)
    out = {}
    for foot in FOOT:
        _, _, bcat = make_case(spec, foot)
        with np.errstate(all="ignore"):
            vb = np.sqrt(np.maximum(bcat(GEO), 0.0))
        rp, sp = E4.rb_pred(GEO, vb)
        cs = E4.chi2s(rp, sp)
        def law_rb(mpair):
            mm = mpair[GEO["idx"]]; v0 = GEO["vN"]; v1 = v0 * vb; sk = GEO["sk_rep"]; o = np.full(7, np.nan)
            for i, (lo, hi) in enumerate(zip(E4.EDGES[:-1], E4.EDGES[1:])):
                b = mm & (sk >= lo) & (sk < hi)
                if b.sum():
                    o[i] = np.median(v1[b & (v1 < wbp.VTCAP)]) / np.median(v0[b & (v0 < wbp.VTCAP)]) - 1
            return o
        def wmean(v, sg):
            ok = np.isfinite(v) & np.isfinite(sg); w = 1 / sg[ok] ** 2
            return float(np.sum(v[ok] * w) / np.sum(w))
        e_t1 = wmean(law_rb(BT["t1"]), BT["sg_t1"]); e_c = wmean(law_rb(BT["cell"]), BT["sg_c"])
        lo_m = BT["Mpair"] < 1.2535
        dm = wmean(law_rb(lo_m), E4.RB_SIG) - wmean(law_rb(~lo_m), E4.RB_SIG)
        z1 = (e_t1 - BT["delta_t1"]) / BT["sig_t1"]; z2 = (e_c - BT["delta_cell"]) / BT["sig_cell"]
        out[foot] = dict(rb=rp.tolist(), chi2_0=cs["chi2_0"], c=cs["c"], chi2_c=cs["chi2_c"], ex_t1=e_t1, ex_cell=e_c,
                         z_t1=z1, z_cell=z2, ap=bool(abs(z1) <= 2 and abs(z2) <= 2), dmass=dm)
    return out


# ------------------------------------------------------------------ calibration (section 4) + tool checks
def calibrate():
    t0 = time.time()
    P("== CALIBRATION (FROZEN_CRITERIA section 4; same code, both footings)" + (f"   *** PLANTED TWIN {TWIN} ***" if TWIN else ""))
    words = []

    def case(label, ok, detail):
        words.append((label, bool(ok), detail))
        P(f"  CAL [{'PASS' if ok else 'MISS'}] {label}: {detail}")

    # tool checks first
    P("-- tool checks")
    A5S = A5["Solver"](A5["eta_newton"](GEXT, wbp.A0_CAN, A5["nu_exp"]), A5["nu_exp"])
    FS0 = FiltSolver(A5["eta_newton"](GEXT, wbp.A0_CAN, A5["nu_exp"]), A5["nu_exp"], 0.0)
    check("T1 FiltSolver(xi = 0) equals ARA5's CW1 solver", float(np.max(np.abs(FS0.gr - A5S.gr))) < 1e-12, f"max |d gr| {float(np.max(np.abs(FS0.gr - A5S.gr))):.1e}")
    q_rar = g1_qumond(KER["nu_RAR"], "canonical", 0.0)
    check("T2 KT7 integral, nu_RAR plain QUMOND canonical: |Q2| = ARA2/ARA3a's 2.4645e-26 within 3 %", abs(q_rar / 2.4645e-26 - 1) < 0.03, f"{q_rar:.4e}")
    qs = abs(q_kt7(KER["simple"], 2.32e-10 / 9.3603e-11, 0.0)); qs2 = abs(q_kt7(KER["simple"], 2.32e-10 / 9.3603e-11, 0.45 ))
    check("T3 KT7 integral, simple nu, KT16's convention (eta = 2.32e-10 / a0): q = 0.348 within 1 % (KT16 README table)", abs(qs / 0.348 - 1) < 0.01, f"q {qs:.4f}")
    s2 = fsolver(KER["nu_RAR"], "canonical", 0.0)
    q2b = s2.q2_route2(0.003) * A0G1["canonical"] ** 1.5 / math.sqrt(GM_SUN)   # FIX F1 (CALIBRATION_FIXES.md): q2_route2 already returns Q2 = 3 c2
    check("T4 second route (CW1 multipole l = 2 near the Sun) vs KT7 integral, nu_RAR canonical, within 5 %", abs(q2b / q_rar - 1) < 0.05, f"{q2b:.4e} vs {q_rar:.4e}")
    ri = g1_iso(KER["nu_RAR"], "canonical", 0.3)
    check("T5 isotropic split field (ARA3a solver, nu_RAR, ell 0.3 pc, n 1, M1) |Q2| = 4.4e-30 within 5 % (ARA3a RESULT)", abs(ri[0] / 4.4e-30 - 1) < 0.05, f"{ri[0]:.3e}")

    # 1 nu_RAR one field no screen: G1 FAILS 6.13x / 6.89x within 2 %
    r = [g1_aqual(KER["nu_RAR"], f)[0] / PARK for f in FOOT]
    case("1 nu_RAR, one field, no screen -> G1 FAILS (6.13x / 6.89x Park within 2 %)",
         abs(r[0] / 6.13 - 1) < 0.02 and abs(r[1] / 6.89 - 1) < 0.02, f"{r[0]:.3f}x / {r[1]:.3f}x Park -> FAILS")
    # 2 mu_10 one field: G1 PASSES and G2 FAILS (gamma about 1.00)
    r10 = [g1_aqual(KER["mu_10"], f)[0] / PARK for f in FOOT]
    gg, v1 = g2_run({"mu_10 AQUAL": dict(kind="aqual", kernel="mu_10")})
    g10 = gg["mu_10 AQUAL"]
    ok2 = all(x <= 1 for x in r10) and g2_word(g10) == "FAILS" and all(abs(np.mean(g10[f]) - 1.0) < 0.03 for f in FOOT)
    case("2 mu_10, one field, no screen -> G1 PASSES and G2 FAILS (gamma_v about 1.00)", ok2,
         f"G1 {r10[0]:.3f}x / {r10[1]:.3f}x Park; gamma [{g10['canonical'][0]:.4f}, {g10['canonical'][1]:.4f}] / [{g10['alt'][0]:.4f}, {g10['alt'][1]:.4f}] -> G2 {g2_word(g10)}")
    # 3 v3s Lstar 21.7 / 22.9: G1 PASSES; G2 reads Newtonian
    w3 = []
    for f, L in (("canonical", 21.7), ("alt", 22.9)):
        w3.append(L * PC / RM_SUN[f] > 0)  # placeholder, real rule below
    g1v = all(gate_G1_v3s(L, f)[0] == "PASSES" for f, L in (("canonical", 21.7), ("alt", 22.9)))
    gg3, _ = g2_run({"v3s21.7": dict(kind="v3s", kernel="simple", L0_m=21.7 * PC, p=0.0), "v3s22.9": dict(kind="v3s", kernel="simple", L0_m=22.9 * PC, p=0.0)})
    newt = abs(np.mean(gg3["v3s21.7"]["canonical"]) - 1.0) < 0.02 and abs(np.mean(gg3["v3s22.9"]["alt"]) - 1.0) < 0.02
    case("3 v3s Lstar 21.7 / 22.9 pc -> G1 PASSES; G2 reads Newtonian", g1v and newt,
         f"G1 {'PASSES' if g1v else 'FAILS'} (C6 Cassini floor 0.069 / 0.063 pc); gamma_v {np.mean(gg3['v3s21.7']['canonical']):.4f} / {np.mean(gg3['v3s22.9']['alt']):.4f}")
    # 4 simple mu, fixed Lstar 0.09 pc: G3 FAILS, Mars ratio within a factor 2 of 1.27e4
    w4, d4, mr = gate_G3_v3s(0.09 * PC, "canonical", detail=True)
    case("4 simple mu, fixed Lstar 0.09 pc -> G3 FAILS (Mars ratio within a factor 2 of ARA6's 1.27e4)",
         w4 == "FAILS" and 0.5 < mr / 1.27e4 < 2.0, f"{d4} (Mars {mr:.3g}x)")
    # 5 nu_RAR unscreened: G6 FAILS 9 of 9
    w5 = [g6_unscreened("nu_RAR", f) for f in FOOT]
    case("5 nu_RAR unscreened -> G6 FAILS (9 of 9 cells)", all(w[0] == "FAILS" and w[1].startswith("9/9") for w in w5), "; ".join(f"{f}: {w[0]} {w[1]}" for f, w in zip(FOOT, w5)))
    # 6 nu_RAR (a): pooled chi2 within 10 % of ARA5's 37.5 / 74.5 (QUMOND, as ARA5's M1); (a') beside: DR4BT1's bare-law excess
    rd = readings(dict(kind="qumond", kernel="nu_RAR"))
    c6 = abs(rd["canonical"]["chi2_0"] / 37.5 - 1) < 0.1 and abs(rd["alt"]["chi2_0"] / 74.5 - 1) < 0.1
    bt_law = {"canonical": (0.099, 0.1515), "alt": (0.123, 0.1868)}
    c6b = all(abs(rd[f]["ex_t1"] / bt_law[f][0] - 1) < 0.1 and abs(rd[f]["ex_cell"] / bt_law[f][1] - 1) < 0.1 for f in FOOT)
    case("6 nu_RAR (a): pooled chi2 within 10 % of ARA5's 37.5 / 74.5; (a') bare-law excess within 10 % of DR4BT1's 0.099 / 0.152 (can) and 0.123 / 0.187 (alt)",
         c6 and c6b, f"chi2 {rd['canonical']['chi2_0']:.1f} / {rd['alt']['chi2_0']:.1f}; (a') cleanest third {rd['canonical']['ex_t1']:+.4f} / {rd['alt']['ex_t1']:+.4f}, lowest-acc {rd['canonical']['ex_cell']:+.4f} / {rd['alt']['ex_cell']:+.4f}")
    # 7 isotropic split field, nu_RAR: gamma_v between 1.23 and 1.33
    gg7, v1 = g2_run({"iso nu_RAR": dict(kind="iso", kernel="nu_RAR")})
    # T6 moved here (FIX F2, CALIBRATION_FIXES.md): V1 is valid only in a call whose two-body benchmark is nu_RAR's
    v1ok = (abs(v1["canonical"][0] - 1.1614) < 0.01 and abs(v1["canonical"][1] - 1.1814) < 0.01 and abs(v1["alt"][0] - 1.1917) < 0.01 and abs(v1["alt"][1] - 1.2267) < 0.01)
    check("T6 e4's V1 inside this run (nu_RAR benchmark call): Arm A reproduces the band anchors within 0.01", v1ok, f"{v1['canonical'][0]:.4f}/{v1['canonical'][1]:.4f}, {v1['alt'][0]:.4f}/{v1['alt'][1]:.4f}")
    g7 = gg7["iso nu_RAR"]
    case("7 isotropic split field with nu_RAR -> gamma_v between 1.23 and 1.33", all(1.23 <= x <= 1.33 for f in FOOT for x in g7[f]),
         f"[{g7['canonical'][0]:.4f}, {g7['canonical'][1]:.4f}] / [{g7['alt'][0]:.4f}, {g7['alt'][1]:.4f}]")
    # 8 nu_RAR clock-carried: H0 FAILS
    w8 = gate_H0(KER["nu_RAR"])
    case("8 nu_RAR, clock-carried -> H0 FAILS", w8[0] == "FAILS", f"{w8[0]}: {w8[1]}")
    wS = gate_H0(KER["simple"])
    check("T7 simple mu (form B's law) meets the clock inertia condition (FAMILIES.md, family N line)", wS[0] == "PASSES", wS[1])
    nmiss = sum(1 for _, o, _ in words if not o); nchk = sum(1 for _, o, _ in CHECKS if not o)
    allok = nmiss == 0 and nchk == 0
    P(f"CALIBRATION {'PASS' if allok else 'FAIL'}: {8 - nmiss}/8 cases, {len(CHECKS) - nchk}/{len(CHECKS)} tool checks ({time.time() - t0:.0f} s)")
    return allok, words


# ------------------------------------------------------------------ gate functions by carrier
def gate_G1_v3s(L_pc, foot):
    floor = {"canonical": 0.069, "alt": 0.063}[foot]    # C6 (covariant_push_2026_10_22/C6_literal_cassini/README.md:49-50), Route N
    return ("PASSES" if L_pc >= floor else "FAILS"), f"Lstar(Sun) {L_pc:.3g} pc vs C6 Cassini floor {floor} pc (QUOTED)"


def gate_G3_v3s(L_m, foot, detail=False, Q2=PARK):
    Lh = L_m * (0.1 if TWIN == "G3" else 1.0)
    hh = GM_SUN / Lh ** 2                              # the hedgehog GM/Lstar^2 (C6 README:45)
    mars = (hh + (2 / 3) * Q2 * R_MARS) / B_MARS
    sat = (hh + (2 / 3) * Q2 * R_SAT) / B_SAT
    w = "PASSES" if (mars <= 1 and sat <= 1) else "FAILS"
    d = f"hedgehog GM/L^2 {hh:.2e} m/s^2 + tide: Mars {mars:.3g}x, Saturn {sat:.3g}x bound"
    return (w, d, mars) if detail else (w, d)


# ------------------------------------------------------------------ the grammar (section 1)
KERNELS = list(KER)
COUPLINGS = ["AQUAL", "QUMOND", "ISO"]
LSTAR_PC = [0.01, 0.03, 0.09, 0.3, 1.0, 3.0, 10.0, 22.9, 100.0]
EPS = [0.25, 0.5, 1.0, 2.0]
PGRID = [0.0, 0.25, 1 / 3, 0.45, 0.5, 1.0]
L0_GRID = [("1 r_M", 1.0, None), ("2 r_M", 2.0, None), ("4 r_M", 4.0, None), ("10 pc", None, 10.0)]
ISO_ELL = [0.3, 1.0, 3.0]


def screens():
    S = [dict(sid="none")]
    S += [dict(sid=f"Lstar {L:g} pc", L0_pc=L, p=0.0) for L in LSTAR_PC]
    S += [dict(sid=f"eps {e:g} r_M", eps=e, p=0.5) for e in EPS]
    for lab, rm, pc in L0_GRID:
        for p in PGRID:
            S.append(dict(sid=f"L0 {lab} M^{p:.3g}", L0_rM=rm, L0_pc=pc, p=p))
    return S


def L0_m(sc, foot):
    if "eps" in sc:
        return sc["eps"] * RM_SUN[foot]
    if sc.get("L0_rM") is not None:
        return sc["L0_rM"] * RM_SUN[foot]
    return sc["L0_pc"] * PC


def draws():
    out = []
    for k in KERNELS:
        for cpl in COUPLINGS:
            for sc in screens():
                ells = ISO_ELL if (cpl == "ISO" and sc["sid"] == "none") else [None]
                for ell in ells:
                    for clock in ("off", "on"):
                        for content in ("none", "CDE"):
                            out.append(dict(kernel=k, coupling=cpl, screen=sc, ell=ell, clock=clock, content=content))
    return out


def did(d):
    s = d["screen"]["sid"] + (f" (ell {d['ell']:g} pc)" if d["ell"] else "")
    return f"{d['kernel']} | {d['coupling']} | {s} | clock {d['clock']} | content {d['content']}"


# ------------------------------------------------------------------ dedup (section 5)
def dedup(d):
    k, c, sc = d["kernel"], d["coupling"], d["screen"]["sid"]
    if d["clock"] == "on":
        return None   # handled after H0 (family N quote)
    if sc == "none" and k == "nu_RAR" and c == "AQUAL":
        return ("G1", "FAILS", "QUOTED: ARA2 / CT2 step 1 row 1 (unscreened AQUAL, law's mu): S3 6.13x / 6.89x Park (q2_aqual_new.out)")
    if sc == "none" and c == "QUMOND" and k in ("nu_RAR", "simple"):
        return ("G1", "FAILS", "QUOTED: CT2 step 1 row 2 (unscreened QUMOND, law's nu): Q2 1.70-3.70x Hees; simple nu 7.88x / 9.05x Park (KT16)")
    if sc == "none" and c == "QUMOND" and k == "beta_2.5":
        return ("G1", "FAILS", "QUOTED: CT2 step 1 row 4 / D7c (sharper mu, beta >= 2.5, QUMOND): alt E0 1.19-1.23x Hees; not the law")
    if c == "ISO" and k == "nu_RAR" and sc == "none":
        return ("G2", "FAILS", "QUOTED: family A (ARA3_isotropic_external_field/RESULT.md line 1): gamma_v 1.23-1.33 above Arm A's band; G6 not evaluated there")
    return None


# ------------------------------------------------------------------ evaluation
def eval_draw(d, g2queue):
    """returns (rows [(gate, word, detail)], first_fail, status) ; G2 placed in g2queue when reached."""
    k = KER[d["kernel"]]; c = d["coupling"]; sc = d["screen"]
    rows = []
    dd = dedup(d)
    if dd:
        return [(dd[0], dd[1], dd[2])], dd[0], "dedup"
    clock_carried = d["clock"] == "on" or (c == "AQUAL" and sc["sid"] != "none")
    if clock_carried:
        w, det = gate_H0(k); rows.append(("H0", w, det))
        if w == "FAILS":
            return rows, "H0", "evaluated"
    else:
        rows.append(("H0", "NOT APPLICABLE", "carrier is not a dynamical clock"))
    if d["clock"] == "on":
        rows.append(("G1", "PASSES", "QUOTED family N: the moving Sun's |Q2| <= 0.013 of Park (estimate; famN RESULT)"))
        rows.append(("G3", "PASSES", "QUOTED family N: phantom stripped by motion (>= 220 km/s through the clock frame)"))
        rows.append(("G6", "PASSES", "QUOTED: moving clusters Newtonian; D10's Newton row dchi2 0.05-2.47 < 3.84 in every cell"))
        rows.append(("G2", "FAILS", "QUOTED family N: moving binaries keep <= 1.4e-4 of the static boost: Newtonian (computed for ARA2's couplings; the kernel enters via the clock's response speed, not recomputed)"))
        g2queue.append((d, dict(kind="newton", kernel=d["kernel"]), True))
        return rows, "G2", "quoted"
    worst = {}
    # ---------------- G1
    if c == "AQUAL" and sc["sid"] == "none":
        v = [g1_aqual(k, f)[0] for f in FOOT]
        w = "PASSES" if all(x <= PARK for x in v) else "FAILS"
        rows.append(("G1", w, f"|Q2| {v[0]/PARK:.3g}x / {v[1]/PARK:.3g}x Park (ARA2 solver, kernel's mu)"))
        Q2s = v
    elif c == "AQUAL":   # v3s stiffness, length at the Sun = L0 (M = 1)
        Ls = [L0_m(sc, f) / PC for f in FOOT]
        ws = [gate_G1_v3s(Ls[i], f) for i, f in enumerate(FOOT)]
        w = "PASSES" if all(x[0] == "PASSES" for x in ws) else "FAILS"
        rows.append(("G1", w, "; ".join(x[1] for x in ws)))
        Q2s = [PARK, PARK]
    elif c == "QUMOND":
        xis = [0.0 if sc["sid"] == "none" else L0_m(sc, f) / RM_SUN[f] for f in FOOT]
        v = [g1_qumond(k, f, xis[i]) for i, f in enumerate(FOOT)]
        w = "PASSES" if all(x <= PARK for x in v) else "FAILS"
        rows.append(("G1", w, f"|Q2| {v[0]/PARK:.3g}x / {v[1]/PARK:.3g}x Park (filtered QUMOND, KT7 integral, xi(Sun) {xis[0]:.3g} / {xis[1]:.3g} r_M)"))
        Q2s = v
    else:  # ISO
        ell = d["ell"] if sc["sid"] == "none" else None
        ells = [ell if ell else L0_m(sc, f) / PC for f in FOOT]
        v = [g1_iso(k, f, ells[i]) for i, f in enumerate(FOOT)]
        w = "PASSES" if all(x[0] <= PARK for x in v) else "FAILS"
        rows.append(("G1", w, f"|Q2| {v[0][0]/PARK:.3g}x / {v[1][0]/PARK:.3g}x Park (ARA3a split field, ell(Sun) {ells[0]:.3g} / {ells[1]:.3g} pc)"))
        Q2s = [x[0] for x in v]
    if w == "FAILS":
        return rows, "G1", "evaluated"
    # ---------------- G3
    if c == "AQUAL" and sc["sid"] == "none":
        g = [g3_qumond(k, f, 0.0, Q2s[i]) for i, f in enumerate(FOOT)]
        rat = max(max((m + t) / b for m, t, b in gi.values()) for gi in g)
        w = "PASSES" if all(max(m, t) <= b for gi in g for m, t, b in gi.values()) else "FAILS"
        rows.append(("G3", w, f"worst (monopole + tide)/bound {rat:.3g} (monopole: QUMOND multipoles with the kernel's nu, STAND-IN for AQUAL)"))
    elif c == "AQUAL":
        ws = [gate_G3_v3s(L0_m(sc, f), f) for f in FOOT]
        w = "PASSES" if all(x[0] == "PASSES" for x in ws) else "FAILS"
        rows.append(("G3", w, "; ".join(x[1] for x in ws)))
    elif c == "QUMOND":
        xis = [0.0 if sc["sid"] == "none" else L0_m(sc, f) / RM_SUN[f] for f in FOOT]
        g = [g3_qumond(k, f, xis[i], Q2s[i]) for i, f in enumerate(FOOT)]
        w = "PASSES" if all(max(m, t) <= b for gi in g for m, t, b in gi.values()) else "FAILS"
        rows.append(("G3", w, "; ".join(f"{f}: Mars mono {g[i]['Mars'][0]:.2e} tide {g[i]['Mars'][1]:.2e}, Saturn mono {g[i]['Saturn'][0]:.2e} tide {g[i]['Saturn'][1]:.2e}" for i, f in enumerate(FOOT))))
    else:
        ell = d["ell"] if sc["sid"] == "none" else None
        ells = [ell if ell else L0_m(sc, f) / PC for f in FOOT]
        v = [g1_iso(k, f, ells[i]) for i, f in enumerate(FOOT)]
        ok = all(v[i][1] <= B_MARS and v[i][2] <= B_SAT and (2 / 3) * v[i][0] * R_SAT <= B_SAT and (2 / 3) * v[i][0] * R_MARS <= B_MARS for i in range(2))
        w = "PASSES" if ok else "FAILS"
        rows.append(("G3", w, f"monopole Mars {v[0][1]:.2e} / {v[1][1]:.2e}, Saturn {v[0][2]:.2e} / {v[1][2]:.2e} m/s^2 (ARA3a)"))
    if w == "FAILS":
        return rows, "G3", "evaluated"
    # ---------------- G6
    if sc["sid"] == "none" and c in ("AQUAL", "QUMOND"):
        ws = [g6_unscreened(d["kernel"], f) for f in FOOT]
        w = "FAILS" if any(x[0] == "FAILS" for x in ws) else "PASSES"
        lab = ws[0][2] + ("; AQUAL row as STAND-IN for QUMOND" if c == "QUMOND" else "")
        rows.append(("G6", w, f"{ws[0][1]} / {ws[1][1]} [{lab}]"))
    elif c == "ISO":
        ws = [g6_unscreened(d["kernel"], f) for f in FOOT]
        w = "FAILS" if any(x[0] == "FAILS" for x in ws) else "PASSES"
        rows.append(("G6", w, f"STAND-IN: the kernel's unscreened row ({ws[0][1]}); clusters (r_h 16-28 pc) see the isotropic EFE boost for ell << r_h and plain QUMOND for ell >> r_h"))
    elif c == "AQUAL":   # v3s with L(M): D10's L*_95 per cell, majority rule, L of the primary drivers (Pal 4, Pal 14)
        nex = []
        for f in FOOT:
            Lc = [L0_m(sc, f) / PC * (UPS_P1 * GCL[n][0]) ** sc["p"] for n in ("Pal 4", "Pal 14")]
            nex.append(sum(1 for l95 in L95[f] if min(Lc) < l95))
        w = "FAILS" if any(n >= 5 for n in nex) else "PASSES"
        rows.append(("G6", w, f"cells with L(cluster) < D10's L*_95: {nex[0]}/9 / {nex[1]}/9 (QUOTED L*_95; per-cluster length = APPROXIMATION)"))
    else:   # filtered QUMOND at the clusters: Plummer monopole suppression STAND-IN
        fr = []
        for f in FOOT:
            for n in ("Pal 4", "Pal 14"):
                LV, a, R = GCL[n]
                xi_cl = L0_m(sc, f) / PC * (UPS_P1 * LV) ** sc["p"]
                fr.append(smoothed_plummer_frac(a, R, xi_cl))
        if min(fr) >= 0.8:
            ws = [g6_unscreened(d["kernel"], f) for f in FOOT]
            w = "FAILS" if any(x[0] == "FAILS" for x in ws) else "PASSES"
            rows.append(("G6", w, f"STAND-IN: phantom at R_bin >= 80 % of unscreened (f {min(fr):.2f}-{max(fr):.2f}): the kernel's unscreened row applies ({ws[0][1]})"))
        elif max(fr) <= 0.1:
            w = "PASSES"
            rows.append(("G6", w, f"STAND-IN: phantom at R_bin <= 10 % of unscreened (f {min(fr):.3f}-{max(fr):.3f}): Newton's row (D10 dchi2 <= 2.47 in every cell)"))
        else:
            w = "NOT EVALUATED"
            rows.append(("G6", w, f"phantom at R_bin is {min(fr):.2f}-{max(fr):.2f} of unscreened (Pal 4, Pal 14): between the stand-in limits; no machinery for a filtered law in the G6 row"))
    if w == "FAILS":
        return rows, "G6", "evaluated"
    # ---------------- G2 (queued)
    if c == "AQUAL" and sc["sid"] != "none":
        spec = dict(kind="v3s", kernel=d["kernel"], L0_m=None, p=sc["p"], sc=sc)
    elif c == "QUMOND":
        spec = dict(kind="qumond", kernel=d["kernel"], L0_m=None if sc["sid"] == "none" else "tbd", p=sc.get("p", 0.0), sc=sc)
    elif c == "ISO":
        spec = dict(kind="iso", kernel=d["kernel"])
    else:
        spec = dict(kind="aqual", kernel=d["kernel"])
    g2queue.append((d, spec, False))
    return rows, None, "to G2"


def run():
    t0 = time.time()
    ok, cal = calibrate()
    import hashlib
    json.dump(dict(calibration=[dict(case=a, ok=b, detail=c) for a, b, c in cal], checks=[dict(label=a, ok=b, detail=c) for a, b, c in CHECKS],
                   pass_=ok, twin=TWIN, engine_sha256=hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()), open(os.path.join(HERE, "ara7_calibration" + (f"_TWIN_{TWIN}" if TWIN else "") + ".json"), "w"), indent=1)
    if MODE == "calibrate":
        open(os.path.join(HERE, "ara7_calibration" + (f"_TWIN_{TWIN}" if TWIN else "") + ".out"), "w").write("\n".join(OUTP) + "\n")
        return 0 if ok else 1
    if not ok:
        P("Calibration FAILED: no draw is evaluated (section 4).")
        return 1
    P("\n== DRAWS")
    D = draws()
    P(f"  {len(D)} draws (8 kernels x 3 couplings x {len(screens())} screens (+3 ell for ISO/none) x clock on/off x content none/CDE)")
    table, g2q = [], []
    for d in D:
        rows, ff, st = eval_draw(d, g2q)
        table.append(dict(d=d, rows=rows, first=ff, status=st))
    # ---------------- G2 batch, grouped by kernel
    P(f"  G2 queue: {len(g2q)} draws ({sum(1 for x in g2q if x[2])} quoted Newtonian)")
    uniq = {}
    for d, spec, quoted in g2q:
        if quoted:
            continue
        sc = d["screen"]
        key = (spec["kind"], spec["kernel"], sc["sid"])
        uniq.setdefault(key, (d, spec))
    res_g2 = {}
    bykern = {}
    for key, (d, spec) in uniq.items():
        bykern.setdefault(spec["kernel"], {})[key] = (d, spec)
    for kn, items in bykern.items():
        specs = {}
        for key, (d, spec) in items.items():
            sp = dict(spec)
            if sp["kind"] in ("v3s", "qumond") and d["screen"]["sid"] != "none":
                sp["L0_m"] = L0_m(d["screen"], "canonical")   # footing-specific below
            specs["|".join(key)] = (sp, d)
        # footing-specific L0 (r_M-based lengths differ by footing): run each footing's spec through make_case via a wrapper
        run_specs = {}
        for nm, (sp, d) in specs.items():
            run_specs[nm] = sp
        t1 = time.time()
        gg, _ = g2_run_footing_aware(run_specs, {nm: d for nm, (sp, d) in specs.items()})
        res_g2.update(gg)
        P(f"  G2 kernel {kn}: {len(specs)} unique draws ({time.time() - t1:.0f} s)")
    # ---------------- readings for every draw reaching G2 (unique)
    read = {}
    for nm, (d, spec) in {"|".join(k): v for k, v in uniq.items()}.items():
        read[nm] = readings_fa(spec, d)
    newton_read = readings(dict(kind="newton", kernel="simple"))
    # ---------------- assemble
    for row in table:
        if row["status"] != "to G2" and not (row["first"] == "G2" and row["status"] == "quoted"):
            continue
        d = row["d"]
        if row["status"] == "quoted":
            row["posthoc"] = newton_read; row["gamma"] = None
            continue
        key = "|".join((row_spec_kind(d), d["kernel"], d["screen"]["sid"]))
        gg = res_g2[key]; w = g2_word(gg)
        row["rows"].append(("G2", w, "gamma_v [total-mass, corrected] " + " / ".join(f"[{gg[f][0]:.4f}, {gg[f][1]:.4f}]" for f in FOOT) + " vs Arm A's band"))
        row["gamma"] = gg; row["posthoc"] = read[key]
        if w == "FAILS":
            row["first"] = "G2"
        else:
            row["rows"].append(("structural", "NOT EVALUATED", "G4 G5 G7 G9 G13 G14 inherited from carrier/content (not graded here)"))
            row["rows"].append(("G15", "NOT DECIDED", "registered label UNDECIDED (outcome_map_dr4.out, 8dd8f50f84)"))
            row["first"] = "SURVIVOR PENDING AUDIT" if all(r[1] == "PASSES" or r[1] == "NOT APPLICABLE" for r in row["rows"] if r[0] in ("H0", "G1", "G3", "G6", "G2")) else "reaches G15 with NOT EVALUATED rows"
    write_outputs(table, time.time() - t0)
    return 0


def row_spec_kind(d):
    c, sc = d["coupling"], d["screen"]["sid"]
    if c == "AQUAL":
        return "aqual" if sc == "none" else "v3s"
    return "qumond" if c == "QUMOND" else "iso"


def footing_spec(spec, d, foot):
    sp = dict(spec)
    if sp["kind"] in ("v3s", "qumond") and d["screen"]["sid"] != "none":
        sp["L0_m"] = L0_m(d["screen"], foot)
    return sp


def g2_run_footing_aware(specs, dmap):
    kn = {s["kernel"] for s in specs.values()}; k = KER[kn.pop()]
    F_TM = ftm_for(k)
    res = {}
    for foot in FOOT:
        cases = {"Arm A": (E4.make_interp(armA_table(foot)), None), "_tabA": armA_table(foot)}
        for nm, sp in specs.items():
            itp, selfT, _ = make_case(footing_spec(sp, dmap[nm], foot), foot)
            cases[nm] = (itp, selfT)
        with np.errstate(all="ignore"):
            r = E4.one_seed(foot, 4242 + (0 if foot == "canonical" else 1), cases, F_TM)
        for nm in specs:
            res.setdefault(nm, {})[foot] = (r[(nm, "totalmass")][0], r[(nm, "corrected")][0])
    return res, None


def readings_fa(spec, d):
    out = {}
    for foot in FOOT:
        sp = footing_spec(spec, d, foot)
        r = readings(sp)
        out[foot] = r[foot]
    return out


def write_outputs(table, dt):
    cnt = {}
    for row in table:
        cnt[row["first"] or "none"] = cnt.get(row["first"] or "none", 0) + 1
    P("\n== MAP: draws by first failing gate")
    for k_, v in sorted(cnt.items(), key=lambda kv: -kv[1]):
        P(f"  {k_:40s} {v}")
    with open(os.path.join(HERE, "ara7_draws.csv"), "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["draw", "kernel", "coupling", "screen", "clock", "content", "first_failing_gate", "value_at_first_fail", "gate_path",
                     "posthoc_aprime_cleanest_third_can_alt", "posthoc_aprime_lowest_acc_can_alt", "posthoc_aprime_REPORTED",
                     "posthoc_pooled_chi2_can_alt", "posthoc_mass_diff_lo_minus_hi_can_alt", "posthoc_b_gamma_minus_1_max", "posthoc_b_REPORTED"])
        for row in table:
            d = row["d"]; ff = row["first"]
            val = ""
            for g, w, det in row["rows"]:
                if g == ff or (w == "FAILS"):
                    val = det
            path = " > ".join(f"{g}:{w}" for g, w, _ in row["rows"])
            ph = row.get("posthoc")
            if ph:
                ap = " / ".join(f"{ph[f]['ex_t1']:+.4f}" for f in FOOT); ac = " / ".join(f"{ph[f]['ex_cell']:+.4f}" for f in FOOT)
                apr = "REPORTED under (a') POST HOC" if all(ph[f]["ap"] for f in FOOT) else "not reported"
                ch = " / ".join(f"{ph[f]['chi2_0']:.1f}" for f in FOOT); dm = " / ".join(f"{ph[f]['dmass']:+.4f}" for f in FOOT)
                gg = row.get("gamma")
                gm1 = max(max(gg[f]) for f in FOOT) - 1 if gg else 0.0
                br = "REPORTED under (b) POST HOC" if gm1 <= 0.01 else "not reported"
                gtxt = f"{gm1:+.4f}" + ("" if gg else " (quoted Newtonian)")
            else:
                ap = ac = apr = ch = dm = gtxt = br = ""
            wr.writerow([did(d), d["kernel"], d["coupling"], d["screen"]["sid"] + (f" ell {d['ell']:g} pc" if d["ell"] else ""), d["clock"], d["content"],
                         ff, val, path, ap, ac, apr, ch, dm, gtxt, br])
    json.dump(dict(counts=cnt, runtime_s=dt, checks=[dict(label=a, ok=b, detail=c) for a, b, c in CHECKS]),
              open(os.path.join(HERE, "ara7_draws_summary.json"), "w"), indent=1)
    open(os.path.join(HERE, "ara7_engine.out"), "w").write("\n".join(OUTP) + "\n")


if __name__ == "__main__":
    sys.exit(run())

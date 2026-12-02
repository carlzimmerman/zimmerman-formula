#!/usr/bin/env python3
"""ARA3 family F -- Solar-System external-field quadrupole Q2 of the two-field (AeST m_x -> 0 / TeVeS-type) members that
carry Arm A's law nu(y) = 1/(1 - exp(-sqrt y)) exactly in spherical symmetry.

The Gaia DR4 wide-binary fit carried NO registered label when this was written; this script does not use it.
kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.

Field equations (Mistele 2024, arXiv:2305.07742, eqs. 33a,b; derived from his quasi-static action eq. 1 in famF_derive.py):
    lap(Phi - alpha) = 4 pi G_N f_G rho,      div[ mut(|grad alpha|/a0) grad alpha ] = 4 pi G_N f_G rho,
test bodies feel Phi = Phi_hat + alpha with Phi_hat = Phi - alpha (linear: no quadrupole). In spherical symmetry
mut(u) u = f_G y, u = |grad alpha|/a0; carrying nu exactly needs u(y) = y (nu(y) - f_G), i.e. mut = f_G / (nu - f_G).
This is single-valued and elliptic iff dz/dy = d(y nu)/dy - f_G > 0 for all y, i.e. f_G < D_min = 0.967553 (famF_kernel.py).

Two code paths for the same members (units G_N M_sun = a0 = 1, lengths in r_M):
  path A (rescaled): psi = alpha/(1 - f_G) obeys div[m(|grad psi|) grad psi] = 4 pi delta with m(x) = y/x, where
          y (nu(y) - f_G) = (1 - f_G) x; m -> 1 at large x, so ARA2's solver applies unchanged (Phi = -1/r + u);
          q_zz(total) = (1 - f_G) q_zz(psi).
  path B (direct): alpha = -(1 - f_G)/r + u with mut_M(u) = f_G y/u and source f_G; inner-face mu = f_G/(1 - f_G);
          q_zz(total) = q_zz(alpha) directly.
External field: the record's (and Mistele 2024 eq. 52's) algebraic split of the observed Galactic field g_ext:
    y_e nu(y_e) = g_ext/a0 (closure inversion);  Phi_hat carries f_G y_e;  alpha carries u_e = y_e (nu(y_e) - f_G).

Solver: ARA2's q2_aqual_new.py (closure_2026_12_03/ARA2_bare_law_relativistic_action/, never edited) copied and extended
(singular amplitude, inner-face mu and source strength as parameters).

Usage: python3 famF_q2_two_field.py [--twin-F1 | --twin-F2]
  --twin-F1 (planted): the scalar is given g_N (nu - 1) (Phi_hat's weight f_G kept): the law is not carried; check C6 must fail.
  --twin-F2 (planted): path A forgets the factor (1 - f_G) when converting q_zz(psi) to the total; check C3 must fail.
"""
import json
import math
import os
import sys
import time

import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spl
from numpy.polynomial import legendre as npleg

HERE = os.path.dirname(os.path.abspath(__file__))
TWIN_F1 = "--twin-F1" in sys.argv
TWIN_F2 = "--twin-F2" in sys.argv

G_SI = 6.67430e-11
M_SUN = 1.98892e30
GM_SUN = G_SI * M_SUN
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
GEXT = {"prereg primary 1.778e-10": 1.778e-10, "prereg alt convention 2.078e-10": 2.078e-10,
        "record total field 2.32e-10": 2.32e-10}
PARK_2S, HEES_2S = 5.2e-27, 9.0e-27
D_MIN = 0.9675525455590648          # min_y d(y nu)/dy (famF_kernel.py); healthy iff f_G < D_MIN
FG_GRID = [0.0, 0.3, 0.5, 0.7, 0.8, 0.9, 0.95, 0.96]


# ------------------------------------------------------------------ kernel
def nu(y):
    y = np.asarray(y, float)
    return 1.0 / (-np.expm1(-np.sqrt(np.maximum(y, 1e-300))))


def nu_minus_one(y):
    y = np.asarray(y, float)
    return 1.0 / np.expm1(np.sqrt(np.maximum(y, 1e-300)))


def z_of_y(y, fG):
    """scalar gradient (a0 units) that carries nu exactly: u = y (nu - f_G) = y (1 - f_G) + y (nu - 1)."""
    if TWIN_F1:
        return y * nu_minus_one(y)                        # planted: scalar carries g_N (nu - 1) only
    return y * (1.0 - fG) + y * nu_minus_one(y)


def y_of_z(zt, fG):
    """invert z_of_y on the monotone branch (bisection in ln y; valid for f_G < D_MIN)."""
    zt = np.asarray(zt, float)
    lo = np.full_like(zt, math.log(1e-40))
    hi = np.full_like(zt, math.log(1e40))
    lz = np.log(np.maximum(zt, 1e-300))
    for _ in range(160):
        mid = 0.5 * (lo + hi)
        f = np.log(np.maximum(z_of_y(np.exp(mid), fG), 1e-300)) - lz
        lo = np.where(f < 0, mid, lo)
        hi = np.where(f >= 0, mid, hi)
    return np.exp(0.5 * (lo + hi))


def make_m_psi(fG):
    """path A: m(x) = y/x with y (nu - f_G) = (1 - f_G) x  (m -> 1 at large x; f_G = 0 is one-field AQUAL)."""
    def m(x):
        x = np.asarray(x, float)
        return y_of_z((1.0 - fG) * x, fG) / x
    return m


def make_mut_alpha(fG):
    """path B: Mistele's mut(u) = f_G y/u with u = y (nu - f_G)  (-> f_G/(1 - f_G) at large u)."""
    def m(u):
        u = np.asarray(u, float)
        return fG * y_of_z(u, fG) / u
    return m


def mu_newton(x):
    return np.ones_like(np.asarray(x, float))


def dlnmu_dlnx(mufun, x, h=1e-5):
    return (math.log(float(mufun(np.array([x * (1 + h)]))[0])) - math.log(float(mufun(np.array([x * (1 - h)]))[0]))) / (
        math.log(1 + h) - math.log(1 - h))


def y_ext_newton(eta):
    """closure inversion y nu(y) = eta (the record's convention, Amendment 4(b))."""
    lo, hi = 1e-12, eta
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid * float(nu(mid)) < eta:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# ------------------------------------------------------------------ grid (ARA2 verbatim)
class Grid:
    def __init__(self, rin=0.01, rout=1000.0, ns=300, nt=96, lmax=24):
        self.sf = np.linspace(math.log(rin), math.log(rout), ns + 1)
        self.s = 0.5 * (self.sf[1:] + self.sf[:-1])
        self.ds = self.sf[1] - self.sf[0]
        self.r, self.rf = np.exp(self.s), np.exp(self.sf)
        self.tf = np.linspace(0, math.pi, nt + 1)
        self.cf = np.cos(self.tf)
        self.t = 0.5 * (self.tf[1:] + self.tf[:-1])
        self.c = np.cos(self.t)
        self.vol_c = self.cf[:-1] - self.cf[1:]
        self.ns, self.nt, self.lmax = ns, nt, lmax
        self.P = np.array([npleg.legval(self.c, [0] * l + [1]) for l in range(lmax + 1)])
        w = self.vol_c
        Pt = []
        for l in range(lmax + 1):
            v = self.P[l].copy()
            for q in Pt:
                v -= (np.sum(w * v * q) / np.sum(w * q * q)) * q
            v *= math.sqrt((2.0 / (2 * l + 1)) / np.sum(w * v * v))
            Pt.append(v)
        self.Pt = np.array(Pt)


def face_fields(Gd, u, amp):
    """field components of Phi = -amp/r + u at the radial faces (s-, theta-components) and theta faces (ARA2's stencil)."""
    r = Gd.r[:, None]
    phi = -amp / r + u
    rf = Gd.rf[1:-1][:, None]
    dphi_ds = (phi[1:, :] - phi[:-1, :]) / Gd.ds
    dphi_dt = np.gradient(phi, Gd.t, axis=1)
    dphi_dt_f = 0.5 * (dphi_dt[1:, :] + dphi_dt[:-1, :])
    dphi_dtheta = (phi[:, 1:] - phi[:, :-1]) / (Gd.t[1] - Gd.t[0])
    dphi_dsc = np.gradient(phi, Gd.s, axis=0)
    dphi_ds_f = 0.5 * (dphi_dsc[:, 1:] + dphi_dsc[:, :-1])
    return dphi_ds / rf, dphi_dt_f / rf, dphi_ds_f / r, dphi_dtheta / r


def face_mu(Gd, u, mufun, amp):
    a, b, c, d = face_fields(Gd, u, amp)
    gmag_r, gmag_t = np.sqrt(a ** 2 + b ** 2), np.sqrt(c ** 2 + d ** 2)
    return mufun(np.maximum(gmag_r, 1e-300)), mufun(np.maximum(gmag_t, 1e-300))


def face_mu_newton(Gd, u, mufun, amp, h=1e-4):
    """face coefficients of the linearised flux along each face normal: mu (1 + L n_normal^2), L = dln mu/dln x
    (the exact derivative of ARA2's face flux with respect to the face-normal difference; tangential coupling dropped)."""
    a, b, c, d = face_fields(Gd, u, amp)
    out = []
    for gn, gtan in ((a, b), (d, c)):
        g = np.maximum(np.sqrt(gn ** 2 + gtan ** 2), 1e-300)
        mu = mufun(g)
        L = (np.log(mufun(g * math.exp(h))) - np.log(mufun(g * math.exp(-h)))) / (2 * h)
        out.append(mu * (1.0 + L * (gn / g) ** 2))
    return out[0], out[1]


def outer_values(Gd, eta, mufun, amp, src):
    """Dirichlet data at r_out: uniform background -eta z plus the point source's linear response
    -src / (mu_e sqrt(1+L_e) sqrt(rho^2 + z^2/(1+L_e)))."""
    mu_e = float(mufun(np.array([eta]))[0])
    L_e = dlnmu_dlnx(mufun, eta)
    if not (1.0 + L_e > 0.0):
        L_e = float("nan")          # operator not elliptic at the external field: no linear response exists (NaN flows to the checks)
    R = Gd.rf[-1]
    c = Gd.c
    rho2, z2 = R * R * (1 - c * c), (R * c) ** 2
    phi1 = -src / (mu_e * np.sqrt(1 + L_e) * np.sqrt(rho2 + z2 / (1 + L_e)))
    phi_out = -eta * R * c + phi1
    return phi_out + amp / R, mu_e, L_e


def dtn_matrix(Gd):
    w = Gd.vol_c
    proj = np.array([(2 * l + 1) / 2.0 * Gd.Pt[l] * w for l in range(Gd.lmax + 1)])
    return sum(l * np.outer(Gd.Pt[l], proj[l]) for l in range(Gd.lmax + 1))


def assemble(Gd, mur, mut, u_out, M, mu_out, amp, muin):
    """ARA2's finite-volume operator with Phi = -amp/r + u and inner-face coefficient muin (ARA2: amp = muin = 1)."""
    ns, nt = Gd.ns, Gd.nt
    N = ns * nt
    idx = lambda i, j: i * nt + j
    rows, cols, vals = [], [], []
    rhs = np.zeros(N)
    Ar = Gd.rf[1:-1][:, None] * mur * Gd.vol_c[None, :] / Gd.ds
    sinf = np.sin(Gd.tf[1:-1])
    dc = Gd.c[1:] - Gd.c[:-1]
    Bt = Gd.r[:, None] * (sinf ** 2)[None, :] * mut * Gd.ds / dc[None, :]
    for i in range(ns):
        for j in range(nt):
            k = idx(i, j)
            diag = 0.0
            if i < ns - 1:
                a = Ar[i, j]
                rows += [k]; cols += [idx(i + 1, j)]; vals += [a]; diag -= a
                rhs[k] -= amp * mur[i, j] * Gd.vol_c[j]
            else:
                a = Gd.rf[-1] * mu_out * Gd.vol_c[j] / (0.5 * Gd.ds)
                diag -= a
                rhs[k] -= a * u_out[j]
                rhs[k] -= amp * mu_out * Gd.vol_c[j]
            if i > 0:
                a = Ar[i - 1, j]
                rows += [k]; cols += [idx(i - 1, j)]; vals += [a]; diag -= a
                rhs[k] += amp * mur[i - 1, j] * Gd.vol_c[j]
            if j > 0:
                b = -Bt[i, j - 1]
                rows += [k]; cols += [idx(i, j - 1)]; vals += [b]; diag -= b
            if j < nt - 1:
                b = -Bt[i, j]
                rows += [k]; cols += [idx(i, j + 1)]; vals += [b]; diag -= b
            rows += [k]; cols += [k]; vals += [diag]
    A = sps.csr_matrix((vals, (rows, cols)), shape=(N, N)).tolil()
    rin = Gd.rf[0]
    Kmat = M @ np.linalg.inv(np.eye(nt) + 0.5 * Gd.ds * M)
    for j in range(nt):
        k = idx(0, j)
        rhs[k] += muin * amp * Gd.vol_c[j]
        for jj in range(nt):
            A[k, idx(0, jj)] = A[k, idx(0, jj)] - muin * rin * Kmat[j, jj] * Gd.vol_c[j]
    return A.tocsr(), rhs


def solve(Gd, mufun, eta, amp=1.0, muin=1.0, src=1.0, tol=1e-10, itmax=60):
    """the same discrete equations as ARA2's Picard solver, solved by an inexact Newton iteration (face-normal
    linearisation, backtracking line search on the residual). ARA2's Picard iteration converges for the one-field kernel
    (|L| < 1) but diverges for the stiff two-field kernels (L up to 16 at f_G = 0.96)."""
    u_out, mu_e, L_e = outer_values(Gd, eta, mufun, amp, src)
    M = dtn_matrix(Gd)
    r, c = Gd.r[:, None], Gd.c[None, :]
    u = (-eta * r * c + 0.0 * r).ravel()

    def resid(uv):
        mur, mut = face_mu(Gd, uv.reshape(Gd.ns, Gd.nt), mufun, amp)
        A, rhs = assemble(Gd, mur, mut, u_out, M, mu_e, amp, muin)
        return A @ uv - rhs

    R = resid(u)
    nR = np.linalg.norm(R)
    du = 1.0
    if not np.isfinite(nR):
        return (u * np.nan).reshape(Gd.ns, Gd.nt), 0, float("nan"), mu_e, L_e
    for it in range(itmax):
        er, et = face_mu_newton(Gd, u.reshape(Gd.ns, Gd.nt), mufun, amp)
        J, _ = assemble(Gd, er, et, u_out, M, mu_e, amp, muin)
        step = spl.spsolve(J, -R)
        lam = 1.0
        while True:
            un = u + lam * step
            Rn = resid(un)
            if np.linalg.norm(Rn) < (1 - 1e-4 * lam) * nR or lam < 1.0 / 256:
                break
            lam *= 0.5
        du = lam * np.max(np.abs(step)) / max(1.0, np.max(np.abs(un)))
        u, R, nR = un, Rn, np.linalg.norm(Rn)
        if du < tol:
            break
    return u.reshape(Gd.ns, Gd.nt), it, du, mu_e, L_e


def quadrupole(Gd, u, rfit=(0.012, 0.05)):
    sel = (Gd.r > rfit[0]) & (Gd.r < rfit[1])
    rr = Gd.r[sel]
    a2 = 2.5 * (u[sel, :] * Gd.Pt[2][None, :] * Gd.vol_c[None, :]).sum(1)
    c2, icpt = np.polyfit(rr ** 2, a2, 1)
    spread = float(np.max(np.abs((a2 - icpt) / rr ** 2 / c2 - 1)))
    return 2.0 * c2, spread


def radial_boost_l0(Gd, u, amp):
    """sphere-averaged inward radial force times r^2 of the field -amp/r + u (Newton point mass of strength amp gives amp)."""
    dudr = np.gradient(u, Gd.s, axis=0) / Gd.r[:, None]
    avg = 0.5 * (dudr * Gd.vol_c[None, :]).sum(1)
    return amp + Gd.r ** 2 * avg * 1.0     # inward force = d(Phi)/dr = amp/r^2 + du/dr (l = 0 part)


def q2_si(qzz, a0):
    return 1.5 * qzz * a0 ** 1.5 / math.sqrt(GM_SUN)


def two_field_q(Gd, fG, eta_tot, path="A"):
    """total |q_zz| of the member f_G at observed external field eta_tot = g_ext/a0."""
    yE = y_ext_newton(eta_tot)
    uE = float(z_of_y(yE, fG))                          # scalar's external gradient (a0 units)
    if path == "A":
        x_e = uE / (1.0 - fG)
        u, it, du, mu_e, L_e = solve(Gd, make_m_psi(fG), x_e)
        q, sp = quadrupole(Gd, u)
        fac = 1.0 if TWIN_F2 else (1.0 - fG)
        return fac * q, sp, it, du, dict(yE=yE, uE=uE, x_psi_e=x_e, mu_e=mu_e, L_e=L_e), u
    mut = make_mut_alpha(fG)
    u, it, du, mu_e, L_e = solve(Gd, mut, uE, amp=1.0 - fG, muin=fG / (1.0 - fG), src=fG)
    q, sp = quadrupole(Gd, u)
    return q, sp, it, du, dict(yE=yE, uE=uE, mu_e=mu_e, L_e=L_e), u


def main():
    t0 = time.time()
    tag = "_TWIN_F1" if TWIN_F1 else ("_TWIN_F2" if TWIN_F2 else "")
    out = {"twin_F1": TWIN_F1, "twin_F2": TWIN_F2, "D_min": D_MIN, "fG_grid": FG_GRID, "rows": [], "controls": {}}
    print("ARA3 famF_q2_two_field.py -- two-field (AeST m_x -> 0) Q2 for members carrying nu_RAR; the DR4 wide-binary fit"
          " carried no registered label; not used here." + (f"  [PLANTED TWIN {tag[1:]}]" if tag else ""))
    Gd = Grid()
    checks = []

    # C1 Newton: mu = 1 -> q_zz = 0;  C1b: linear scalar (mut const = f_G/(1-f_G), i.e. J linear) -> q_zz = 0
    u, *_ = solve(Gd, mu_newton, 2.0)
    q0, _ = quadrupole(Gd, u)
    fGl = 0.9
    mlin = lambda x: np.full_like(np.asarray(x, float), fGl / (1 - fGl))
    u, *_ = solve(Gd, mlin, 0.5, amp=1 - fGl, muin=fGl / (1 - fGl), src=fGl)
    q0b, _ = quadrupole(Gd, u)
    checks.append(("C1 phi linear (Newton, and a linear scalar at f_G = 0.9) gives q_zz = 0 to 1e-6",
                   abs(q0) < 1e-6 and abs(q0b) < 1e-6, f"q_zz = {q0:.1e}, {q0b:.1e}"))
    out["controls"]["newton_qzz"] = q0
    out["controls"]["linear_scalar_qzz"] = q0b

    # C2 one-field limit f_G = 0 reproduces ARA2 (0.2705 canonical / 0.2289 alt at the primary field)
    ref = {"canonical": 0.2705, "alt": 0.2289}
    c2 = {}
    for f in A0:
        q, sp, it, du, info, _ = two_field_q(Gd, 0.0, 1.778e-10 / A0[f], "A")
        c2[f] = q
    ok2 = all(abs(abs(c2[f]) / ref[f] - 1) < 2e-3 for f in A0)
    checks.append(("C2 f_G = 0 (one-field limit) reproduces ARA2's |q_zz| 0.2705 / 0.2289 within 0.2 %", ok2,
                   f"{abs(c2['canonical']):.4f} / {abs(c2['alt']):.4f}"))
    out["controls"]["one_field_limit_qzz"] = c2

    # C3 path A (rescaled psi) vs path B (direct alpha, Mistele normalisation) at f_G = 0.9 and 0.96, canonical primary
    c3 = []
    LIGHT = TWIN_F1 or TWIN_F2          # a planted twin runs the light controls only (C1, C2, C3 at 0.9, C6 at 0.5)
    for fG in ((0.9,) if LIGHT else (0.9, 0.96)):
        qa, *_ = two_field_q(Gd, fG, 1.778e-10 / A0["canonical"], "A")
        qb, *_ = two_field_q(Gd, fG, 1.778e-10 / A0["canonical"], "B")
        c3.append((fG, qa, qb, abs(qa / qb - 1)))
    ok3 = all(d < 2e-3 for *_, d in c3)
    checks.append(("C3 path A (rescaled) and path B (direct) agree within 0.2 % at f_G = 0.9, 0.96", ok3,
                   "; ".join(f"f_G {a}: {abs(b):.5f} vs {abs(c):.5f}" for a, b, c, _ in c3)))
    out["controls"]["pathA_vs_pathB"] = [dict(fG=a, qA=b, qB=c) for a, b, c, _ in c3]

    # C4 half resolution, C5 outer boundary 3000 r_M, at f_G = 0.96 canonical (the stiffest healthy member scanned)
    eta_c = 1.778e-10 / A0["canonical"]
    if LIGHT:
        print("  (planted-twin run: C4, C5 skipped)")
    if not LIGHT:
        qf, *_ = two_field_q(Gd, 0.96, eta_c, "A")
        Gh = Grid(ns=150, nt=48, lmax=16)
        qh, *_ = two_field_q(Gh, 0.96, eta_c, "A")
        Go = Grid(rout=3000.0, ns=330)
        qo, *_ = two_field_q(Go, 0.96, eta_c, "A")
        Gr = Grid(ns=450, nt=144, lmax=32)
        qr, *_ = two_field_q(Gr, 0.96, eta_c, "A")
        checks.append(("C4 f_G = 0.96: half resolution within 3 % and 1.5x resolution within 1 % of the production grid",
                       abs(qh / qf - 1) < 0.03 and abs(qr / qf - 1) < 0.01,
                       f"half {abs(qh):.5f}, prod {abs(qf):.5f}, 1.5x {abs(qr):.5f}"))
        checks.append(("C5 f_G = 0.96: outer boundary 1000 -> 3000 r_M moves q_zz by < 1 %", abs(qo / qf - 1) < 0.01,
                       f"{abs(qo):.5f} vs {abs(qf):.5f}"))
        out["controls"]["fG096_resolution"] = dict(prod=qf, half=qh, x15=qr, rout3000=qo)

    # C6 the member carries the law: tiny external field -> l = 0 radial boost f_G + (1-f_G) B_psi = nu(1/r^2)
    c6 = []
    for fG in ((0.5,) if LIGHT else (0.5, 0.96)):
        u, *_ = solve(Gd, make_m_psi(fG), 1e-3)
        Bpsi = radial_boost_l0(Gd, u, 1.0)
        for rr in (0.3, 1.0, 3.0):
            i = int(np.argmin(np.abs(Gd.r - rr)))
            Btot = fG + (1 - fG) * Bpsi[i]
            c6.append((fG, float(Gd.r[i]), Btot, float(nu(1 / Gd.r[i] ** 2)), abs(Btot / float(nu(1 / Gd.r[i] ** 2)) - 1)))
    ok6 = all(d < 3e-3 for *_, d in c6)
    checks.append(("C6 isolated member (eta = 1e-3) gives f_G + (1-f_G) B_psi = nu(1/r^2) within 0.3 % at r = 0.3, 1, 3 r_M",
                   ok6, "; ".join(f"f_G {a} r {b:.2f}: {c:.4f} vs {d:.4f}" for a, b, c, d, _ in c6)))
    out["controls"]["isolated_law"] = [dict(fG=a, r=b, B=c, nu=d) for a, b, c, d, _ in c6]

    if TWIN_F1 or TWIN_F2:      # a planted twin only has to show that the controls catch it
        for lab, ok, det in checks:
            print(f"  [{'PASS' if ok else 'FAIL'}] {lab}   ({det})")
        out["checks"] = [{"label": l, "pass": bool(o), "detail": d} for l, o, d in checks]
        json.dump(out, open(os.path.join(HERE, f"famF_q2_two_field{tag}.json"), "w"), indent=1)
        allok = all(o for _, o, _ in checks)
        print("RESULT:", "controls PASS" if allok else "controls FAIL", f"(planted twin; runtime {time.time()-t0:.0f} s)")
        return 0 if allok else 1

    # production scan
    print()
    print(f"{'f_G':>5s} {'footing':10s} {'external field':32s} {'u_e':>7s} {'L_e':>7s} {'|q_zz|':>8s} {'|Q2| s^-2':>11s} {'/Park2s':>8s}")
    for fG in FG_GRID:
        for f, a0 in A0.items():
            for name, ge in GEXT.items():
                eta = ge / a0
                q, sp, it, du, info, _ = two_field_q(Gd, fG, eta, "A")
                Q2 = q2_si(abs(q), a0)
                row = {"fG": fG, "footing": f, "a0": a0, "g_ext_name": name, "g_ext": ge, "eta": eta, "qzz": q,
                       "Q2_abs_s-2": Q2, "over_park_2sigma": Q2 / PARK_2S, "over_hees_2sigma": Q2 / HEES_2S,
                       "iterations": it, "last_change": du, "harmonic_spread": sp, **info}
                out["rows"].append(row)
                print(f"{fG:5.2f} {f:10s} {name:32s} {info['uE']:7.4f} {info['L_e']:7.3f} {abs(q):8.4f} {Q2:11.3e} "
                      f"{Q2/PARK_2S:8.2f}   ({it} it, change {du:.0e}, spread {sp:.0e})", flush=True)

    prim = [r for r in out["rows"] if r["g_ext"] == 1.778e-10]
    words = {}
    for fG in FG_GRID:
        rr = [r for r in prim if r["fG"] == fG]
        words[str(fG)] = "PASSES" if all(r["Q2_abs_s-2"] <= PARK_2S for r in rr) else "FAILS"
    out["G1_word_by_fG_primary"] = words
    minrow = min(prim, key=lambda r: r["over_park_2sigma"])
    out["min_over_park_primary"] = {k: minrow[k] for k in ("fG", "footing", "over_park_2sigma")}
    print()
    for lab, ok, det in checks:
        print(f"  [{'PASS' if ok else 'FAIL'}] {lab}   ({det})")
    print("\nG1 (|Q2| <= 5.2e-27 s^-2 on both footings at the primary field 1.778e-10), by member f_G:")
    for fG in FG_GRID:
        rr = {r["footing"]: r["over_park_2sigma"] for r in prim if r["fG"] == fG}
        print(f"  f_G = {fG:4.2f}: {rr['canonical']:6.2f}x / {rr['alt']:6.2f}x Park  -> {words[str(fG)]}")
    print(f"  smallest ratio over the healthy members scanned: {minrow['over_park_2sigma']:.2f}x "
          f"(f_G = {minrow['fG']}, {minrow['footing']})")
    print(f"runtime {time.time()-t0:.0f} s")
    out["checks"] = [{"label": l, "pass": bool(o), "detail": d} for l, o, d in checks]
    json.dump(out, open(os.path.join(HERE, f"famF_q2_two_field{tag}.json"), "w"), indent=1)
    allok = all(o for _, o, _ in checks)
    print("RESULT:", "controls PASS" if allok else "controls FAIL")
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main())

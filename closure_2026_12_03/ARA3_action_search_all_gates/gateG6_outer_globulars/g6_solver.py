"""G6 solvers: one-field AQUAL with a general kernel, embedded in a uniform external field, on D10's grid.

The record's D10 solver (doors_push_2026_10_22/D10_native_Lstar/d10_solver.py) is imported read-only for its grid
operators (Grid2D), Plummer functions and Jeans projection. Only the flux law changes: D10 hard-codes
p(v) = v / (1 + |v|) (AQUAL mu = x/(1+x)); here p(v) = q(|v|) v with q = 1 - mu, for any kernel.

    lap psi = div p(grad chi),   chi = Phi_N + psi + (Lam^2/2) div p(grad chi),   grad Phi = grad Phi_N + grad psi.

At Lam = 0 this is AQUAL: div[mu(|grad Phi|) grad Phi] = lap Phi_N. Units: a0 for accelerations, Plummer a for lengths.
"""
import math
import os
import sys
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl
from scipy.special import k1 as besk1

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
D10DIR = os.path.join(REPO, "doors_push_2026_10_22", "D10_native_Lstar")
sys.path.insert(0, D10DIR)
import d10_solver as D10  # noqa: E402  (read-only import of the record's solver)

Grid2D, plummer_gN, plummer_phi, jeans = D10.Grid2D, D10.plummer_gN, D10.plummer_phi, D10.jeans


# ------------------------------------------------------------------ kernels
class Kernel:
    """q(x) = 1 - mu(x), dq/dx, and the algebraic law nu(y) (v = nu(gN) gN for spherical AQUAL)."""
    name = "?"

    def q(self, x):
        raise NotImplementedError

    def dq(self, x):
        raise NotImplementedError

    def nu(self, y):
        raise NotImplementedError

    def mu(self, x):
        return 1.0 - self.q(x)


class Simple(Kernel):
    name = "simple mu = x/(1+x) (D10)"

    def q(self, x):
        return 1.0 / (1.0 + x)

    def dq(self, x):
        return -1.0 / (1.0 + x) ** 2

    def nu(self, y):
        y = np.asarray(y, float)
        return 0.5 * (1.0 + np.sqrt(1.0 + 4.0 / y))


def rar_s_of_x(x, iters=80):
    """s = sqrt(y) solving s^2 = x (1 - e^-s)  (x mu(x) = y with mu = 1 - e^-sqrt(y)).
    g(s) = s^2 + x expm1(-s) is convex with g(s0) >= 0 at s0 = min(x, sqrt x) >= root, so Newton converges from above."""
    x = np.asarray(x, float)
    s = np.minimum(x, np.sqrt(x))
    for _ in range(iters):
        g = s * s + x * np.expm1(-s)
        gp = 2.0 * s - x * np.exp(-s)
        ds = np.where(gp > 0, g / np.where(gp > 0, gp, 1.0), 0.0)
        s = np.maximum(s - ds, 0.0)
        if np.all(np.abs(ds) <= 1e-15 * np.maximum(s, 1e-300)):
            break
    return s


class RAR(Kernel):
    """Arm A: nu(y) = 1/(1 - exp(-sqrt y)); AQUAL form mu(x) = 1 - exp(-sqrt y(x)), so q(x) = exp(-sqrt y(x))."""
    name = "nu_RAR = 1/(1 - exp(-sqrt y)) (Arm A)"

    def q(self, x):
        return np.exp(-rar_s_of_x(x))

    def dq(self, x):
        s = rar_s_of_x(x)
        em = -np.expm1(-s)                                   # 1 - e^-s
        dxds = (2.0 * s * em - s * s * np.exp(-s)) / (em * em)
        small = s < 1e-6
        dxds = np.where(small, 1.0 + s, dxds)                # series x = s + s^2/2 + ...
        return -np.exp(-s) / dxds

    def nu(self, y):
        y = np.asarray(y, float)
        return 1.0 / (-np.expm1(-np.sqrt(y)))

    def mu(self, x):
        return -np.expm1(-rar_s_of_x(x))


class TwinRAR(RAR):
    """PLANTED TWIN: the solver evaluates nu_RAR at x instead of y: mu(x) = 1 - exp(-sqrt x). nu() stays correct,
    so the independent algebraic check sees the slip."""
    name = "TWIN: mu(x) = 1 - exp(-sqrt x)  (argument slip)"

    def q(self, x):
        return np.exp(-np.sqrt(np.asarray(x, float)))

    def dq(self, x):
        x = np.maximum(np.asarray(x, float), 1e-300)
        return -np.exp(-np.sqrt(x)) / (2.0 * np.sqrt(x))


class MuN(Kernel):
    """mu_n(x) = x / (1 + x^n)^(1/n); nu_n(y) = [(1 + sqrt(1 + 4 y^-n)) / 2]^(1/n)."""

    def __init__(self, n):
        self.n = float(n)
        self.name = f"mu_{n} = x/(1+x^{n})^(1/{n})"

    def q(self, x):
        # 1 - (1 + x^-n)^(-1/n), written without cancellation
        x = np.maximum(np.asarray(x, float), 1e-300)
        return -np.expm1(-np.log1p(x ** (-self.n)) / self.n)

    def mu(self, x):
        x = np.asarray(x, float)
        return x / (1.0 + x ** self.n) ** (1.0 / self.n)

    def dq(self, x):
        x = np.asarray(x, float)
        return -(1.0 + x ** self.n) ** (-1.0 / self.n - 1.0)

    def nu(self, y):
        y = np.asarray(y, float)
        return (0.5 * (1.0 + np.sqrt(1.0 + 4.0 * y ** (-self.n)))) ** (1.0 / self.n)


def law_v(kernel, gN):
    gN = np.asarray(gN, float)
    return kernel.nu(gN) * gN


# ------------------------------------------------------------------ the solver (D10's structure, general flux law)
def _pflux(K, vn, vt, vne, vte):
    """normal flux p_n(v) - p_n(v_e) and its derivatives wrt (vn, vt); p = q(|v|) v."""
    vm = np.sqrt(vn * vn + vt * vt)
    vme = np.sqrt(vne * vne + vte * vte)
    qv = K.q(vm)
    F = vn * qv - vne * K.q(vme)
    vmc = np.maximum(vm, 1e-300)
    dqv = K.dq(vm)
    dn = qv + vn * vn * dqv / vmc
    dt_ = vn * vt * dqv / vmc
    return F, dn, dt_


class GSolver:
    def __init__(s, g, y, xe, K, Lam=0.0, isolated=False):
        s.g, s.y, s.xe, s.K, s.Lam, s.iso = g, y, xe, K, Lam, isolated
        s.lam2 = 0.5 * Lam ** 2
        s.phiN = plummer_phi(g.r2d, y)
        s.ber = xe * np.cos(g.fr_t); s.bet_r = -xe * np.sin(g.fr_t)
        s.btr = xe * np.cos(g.ft_t); s.btt = -xe * np.sin(g.ft_t)
        s.bor = xe * np.cos(g.fo_t); s.bot = -xe * np.sin(g.fo_t)
        if isolated:
            ro = g.re[-1]; Mfrac = ro ** 3 / (1 + ro ** 2) ** 1.5
            s.vout = float(law_v(K, y * Mfrac / ro ** 2))

    def divp(s, chi):
        g, K = s.g, s.K
        vn = g.Dr @ chi + s.ber; vt = g.Tr @ chi + s.bet_r
        Fr, ar, br = _pflux(K, vn, vt, s.ber, s.bet_r)
        vn2 = g.Dt @ chi + s.btt; vt2 = g.Tt @ chi + s.btr
        Ft, at, bt = _pflux(K, vn2, vt2, s.btt, s.btr)
        if s.iso:
            Fo = np.full(g.Nt, s.vout * float(K.q(s.vout)))
            D = g.Divr @ Fr + g.Divt @ Ft + g.Divo @ Fo
            J = g.Divr @ (sp.diags(ar) @ g.Dr + sp.diags(br) @ g.Tr) + g.Divt @ (sp.diags(at) @ g.Dt + sp.diags(bt) @ g.Tt)
            return D, J, Fo
        vn3 = g.Do @ chi + s.bor; vt3 = g.To @ chi + s.bot
        Fo, ao, bo = _pflux(K, vn3, vt3, s.bor, s.bot)
        D = g.Divr @ Fr + g.Divt @ Ft + g.Divo @ Fo
        J = (g.Divr @ (sp.diags(ar) @ g.Dr + sp.diags(br) @ g.Tr) + g.Divt @ (sp.diags(at) @ g.Dt + sp.diags(bt) @ g.Tt)
             + g.Divo @ (sp.diags(ao) @ g.Do + sp.diags(bo) @ g.To))
        return D, J, Fo

    def lap_psi(s, psi, Fo):
        g = s.g
        if s.iso:
            return g.Divr @ (g.Dr @ psi) + g.Divt @ (g.Dt @ psi) + g.Divo @ Fo, (g.Divr @ g.Dr + g.Divt @ g.Dt)
        return g.Lap @ psi, g.Lap

    def resid(s, U):
        n = s.g.n; chi, psi = U[:n], U[n:]
        D, J, Fo = s.divp(chi)
        Lp, Lop = s.lap_psi(psi, Fo)
        R1 = Lp - D
        R2 = chi - s.phiN - psi - s.lam2 * D
        I = sp.identity(n, format="csr")
        Jac = sp.bmat([[-J, Lop], [I - s.lam2 * J, -I]], format="lil")
        if s.iso:
            kk = s.g.k(s.g.Nr - 1, 0); R1[kk] = psi[kk]
            Jac[kk, :] = 0; Jac[kk, n + kk] = 1.0
        return np.concatenate([R1, R2]), Jac.tocsc()

    def solve(s, U0=None, tol=1e-10, maxit=60):
        n = s.g.n
        U = np.concatenate([s.phiN.copy(), np.zeros(n)]) if U0 is None else U0.copy()
        fin = np.inf
        for it in range(maxit + 1):
            F, Jac = s.resid(U)
            sc = 1.0 / np.maximum(abs(Jac).max(axis=1).toarray().ravel(), 1e-300)
            fin = float(np.linalg.norm(sc * F, np.inf))
            if fin < tol or it == maxit:
                break
            dU = -spl.spsolve(sp.diags(sc) @ Jac, sc * F)
            al = 1.0
            for _ in range(30):
                Fn, _ = s.resid(U + al * dU)
                if np.all(np.isfinite(Fn)) and np.linalg.norm(sc * Fn, np.inf) < (1 - 1e-4 * al) * fin:
                    break
                al *= 0.5
            U = U + al * dU
        s.U, s.res, s.it = U, fin, it
        return U, fin, it

    def field_monopole(s, U=None):
        g = s.g; U = s.U if U is None else U
        psi0 = g.monopole(U[g.n:])
        rf = g.re[1:-1]
        dpsi = np.diff(psi0) / np.diff(g.rc)
        return rf, plummer_gN(rf, s.y) + dpsi


# ------------------------------------------------------------------ Jeans with a tracer of its own Plummer scale
def jeans_tracer(rf, gr, Rlist, b=1.0):
    """isotropic Jeans for a Plummer tracer of scale b (mass Plummer scale 1) in the radial field gr(rf);
    projected sigma_p^2 at R in Rlist.  b = 1 is D10's jeans() (same quadrature)."""
    lr = np.log(rf)
    r = np.geomspace(rf[0], rf[-1], 6000)
    g = np.interp(np.log(r), lr, gr)
    rho = (3 / (4 * np.pi * b ** 3)) * (1 + (r / b) ** 2) ** -2.5
    f = rho * g
    seg = 0.5 * (f[1:] + f[:-1]) * np.diff(r)
    P = np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]])
    out = []
    t = np.concatenate([[0.0], np.geomspace(1e-5, r[-1], 4000)])
    for R in Rlist:
        rr = np.sqrt(R * R + t * t)
        Pv = np.interp(rr, r, P, right=0.0)
        I = np.trapz(Pv, t) * 2.0
        Sig = (1 / (np.pi * b * b)) * (1 + (R / b) ** 2) ** -2
        out.append(I / Sig)
    return np.array(out)


# ------------------------------------------------------------------ Route F (linear about the background, Lam = 0)
def routeF_monopole(K, y, xe, r, nc=64, nk=6000):
    """linear monopole radial field (psi + Newton) at radius r for kernel K about the uniform background x_e:
    m = c^2 m_par + (1 - c^2) m_perp with m_par = q + x q'(x), m_perp = q(x) at x = x_e; psi_hat/PhiN_hat = m/(1 - m)."""
    c, w = np.polynomial.legendre.leggauss(nc)
    qe = float(K.q(xe)); dqe = float(K.dq(xe))
    mpar = qe + xe * dqe; mper = qe
    m = c * c * mpar + (1 - c * c) * mper
    k = np.geomspace(1e-6, 60.0, nk)
    ker = np.broadcast_to(m / (1 - m), (len(k), len(m)))
    chi0 = 0.5 * (ker * w[None, :]).sum(1)
    z = k * r
    j1 = np.where(z < 1e-3, z / 3 - z ** 3 / 30, np.sin(z) / z ** 2 - np.cos(z) / z)
    psi_r = (2 * y / np.pi) * np.trapz(k ** 3 * besk1(k) * chi0 * j1, np.log(k))
    return plummer_gN(r, y) + psi_r

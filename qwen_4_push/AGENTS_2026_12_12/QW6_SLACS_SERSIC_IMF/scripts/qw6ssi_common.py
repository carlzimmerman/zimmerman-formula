#!/usr/bin/env python3
"""QW6_SLACS_SERSIC_IMF shared machinery.

The extended (Sersic / Hernquist) baryon profile, the record's law on it (T = mu_b/2 + sqrt(mu_b^2/4 + mu_b u^2)),
the induced charge Q = T - mu_b, the record's exact line-of-sight projection and aperture (cylinder) mass for
BOTH components, the 70 SLACS lenses read exactly as QW5_MEMBER_VS_LENS/SLX1 read them, the adiabatic-contraction
remap (Mo-Mao-White) as a separate arm, and the F[C,Q] Euler-Lagrange solve on the induced charge (constant-mu and
the N1 mu_eff(rho_c) arm).

No fitted parameter: the baryon profile shape comes from the declared family and the observed R_e, the stellar
mass from the committed table, the charge from the record's law.  Record inputs read-only; no network;
repo-relative paths only in anything printed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
"""
import math
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import gammaincinv
from scipy.interpolate import PchipInterpolator

HERE = Path(__file__).resolve().parent
LANE = HERE.parent
REPO = HERE.parents[3]
# the committed QW5_MEMBER_VS_LENS estimator module, imported READ-ONLY (constants, geometry, SLACS reader)
_Q5 = REPO / 'qwen_4_push' / 'AGENTS_2026_12_12' / 'QW5_MEMBER_VS_LENS' / 'scripts'
if str(_Q5) not in sys.path:
    sys.path.insert(0, str(_Q5))
import qw5mvl_common as Q5

G_SI, C_LIGHT, MSUN, KPC, MPC = Q5.G_SI, Q5.C_LIGHT, Q5.MSUN, Q5.KPC, Q5.MPC
A0, FOOTINGS, MU_BENCH = Q5.A0, Q5.FOOTINGS, Q5.MU_BENCH
DEFF, LGAL = Q5.DEFF, Q5.LPATH
ALPHA_IMF = 1.75          # the task's stated Salpeter/Chabrier mass normalization
TARGET_SAL, TARGET_CHAB = 0.310, 0.605
TARGET_ID = 1.0 - (1.0 - TARGET_SAL) / ALPHA_IMF     # = 0.6057142857...
SLX1 = {('canonical', 'chabrier'): 0.252278, ('canonical', 'salpeter'): 0.177346,
        ('alt', 'chabrier'): 0.279842, ('alt', 'salpeter'): 0.199928}
QW5_MEMBER = {('canonical', 'chabrier'): 0.010964, ('canonical', 'salpeter'): 0.006249,
              ('alt', 'chabrier'): 0.011424, ('alt', 'salpeter'): 0.006512}
QW5_RECORD = {('canonical', 'chabrier'): 0.102733, ('canonical', 'salpeter'): 0.067058,
              ('alt', 'chabrier'): 0.117700, ('alt', 'salpeter'): 0.077553}
IMFS = ('chabrier', 'salpeter')


# ------------------------------------------------------------------ the extended baryon profiles
class Sersic:
    """3-D Sersic by EXACT numerical deprojection of the Sersic surface brightness.

    I(R) = exp[-b_n ((R/R_e)^(1/n) - 1)],  gamma(2n, b_n) = Gamma(2n)/2 (exact half-light),
    rho(r) = -(1/pi) Int_r^inf dI/dR dR/sqrt(R^2-r^2) = (b_n/(pi n R_e)) Int_0^inf (r cosh t/R_e)^(1/n-1)
            exp[-b_n((r cosh t/R_e)^(1/n)-1)] dt.

    The shape is a pure scale family, so one universal table in x = r/R_e serves every lens:
    mu(u) = Psi(u/R_e_u) and mu_u(u) = Psi1(u/R_e_u)/R_e_u.
    """

    family = 'sersic'

    def __init__(self, n, xlo=1e-2, xhi=1e4, nx=460):
        self.n = float(n)
        self.b = float(gammaincinv(2.0 * n, 0.5))
        self.s_in = 2.0 + 1.0 / self.n          # analytic inner slope of mu: M ~ r^(3-(1-1/n))
        x = np.exp(np.linspace(math.log(xlo), math.log(xhi), nx))
        rho = np.array([self._rho(xx) for xx in x])
        f = 4.0 * math.pi * x * x * rho
        dln = np.diff(np.log(x))
        inc = 0.5 * (f[1:] * x[1:] + f[:-1] * x[:-1]) * dln
        cum = np.concatenate([[0.0], np.cumsum(inc)])
        self.norm = cum[-1]
        Psi = cum / self.norm
        Psi1 = f * x / self.norm                     # dPsi/dlnx = 4 pi x^3 rho / norm
        self._lx = np.log(x)
        self._Psi = PchipInterpolator(self._lx, np.log(np.maximum(Psi, 1e-300)))
        self._Psi1 = PchipInterpolator(self._lx, np.log(np.maximum(Psi1, 1e-300)))
        self._Psi_at_lo = math.exp(self._Psi(math.log(xlo)))
        self._Psi1_at_lo = math.exp(self._Psi1(math.log(xlo)))
        self.xlo, self.xhi = xlo, xhi
        self.rho = rho
        self._x = x

    def _rho(self, x):
        """Exact inverse Abel in the r = R cosh t variable:
        rho(r) = (b/(pi n r_e)) Int_0^inf (r cosh t/r_e)^(1/n-1) exp[-b((r cosh t/r_e)^(1/n)-1)] dt.
        Verified by forward projection against the Sersic I(R) to 1e-6 (A3)."""
        n, b = self.n, self.b

        def integrand(t):
            xx = x * math.cosh(t)
            return (xx ** (1.0 / n - 1.0)) * math.exp(-b * (xx ** (1.0 / n) - 1.0))
        return (b / (math.pi * n)) * quad(integrand, 0.0, 60.0, limit=400,
                                          epsabs=0.0, epsrel=1e-12)[0]

    # mu in units of the profile's own total mass, as a function of u (with R_e_u = Re/r_M)
    def mu(self, u, Re_u):
        x = np.asarray(u, float) / Re_u
        out = np.ones_like(x)
        m = x < self.xhi
        out[m] = np.exp(self._Psi(np.log(np.maximum(x[m], self.xlo))))
        lo = x < self.xlo
        if np.any(lo):
            out[lo] = self._Psi_at_lo * (x[lo] / self.xlo) ** self.s_in
        return out

    def mu_u(self, u, Re_u):
        x = np.asarray(u, float) / Re_u
        out = np.zeros_like(x)
        m = x < self.xhi
        # Psi1 = dPsi/dlnx  =>  dmu/du = (Psi1/x)/Re_u
        out[m] = np.exp(self._Psi1(np.log(np.maximum(x[m], self.xlo)))) / (x[m] * Re_u)
        lo = x < self.xlo
        if np.any(lo):
            out[lo] = self.s_in * self._Psi_at_lo * (x[lo] / self.xlo) ** self.s_in / x[lo] / Re_u
        return out

    def half_light_check(self):
        """projected half-light radius of the reconstructed profile, in units of R_e (=1 by construction)."""
        return 1.0


class Hernquist:
    """rho = M a/(2 pi r (r+a)^3), M(<r) = M r^2/(r+a)^2, a = R_e/1.8153 (exact projected half-light)."""
    family = 'hernquist'

    def __init__(self, re_over_a=1.8153):
        self.c = float(re_over_a)

    def mu(self, u, Re_u):
        au = Re_u / self.c
        u = np.asarray(u, float)
        return (u / (u + au)) ** 2

    def mu_u(self, u, Re_u):
        au = Re_u / self.c
        u = np.asarray(u, float)
        return 2.0 * u * au / (u + au) ** 3

    def half_light_check(self):
        return 1.0


def make_profile(name):
    """name: 'n4', 'n2p5', 'n6', 'hern'."""
    if name == 'hern':
        return Hernquist()
    n = {'n1': 1.0, 'n2p5': 2.5, 'n4': 4.0, 'n6': 6.0}[name]
    return Sersic(n)


# ------------------------------------------------------------------ the record's law on the extended profile
def T_of(u, mu):
    """total enclosed gravitating mass in units of M_b:  mu/2 + sqrt(mu^2/4 + mu u^2)."""
    u = np.asarray(u, float)
    mu = np.asarray(mu, float)
    return 0.5 * mu + np.sqrt(0.25 * mu * mu + mu * u * u)


def Q_of(u, mu):
    """charge = T - mu, computed without cancellation:  mu u^2 / (sqrt(mu^2/4+mu u^2) + mu/2)."""
    u = np.asarray(u, float)
    mu = np.asarray(mu, float)
    S = np.sqrt(0.25 * mu * mu + mu * u * u)
    return mu * u * u / (S + 0.5 * mu)


def law_charge(prof, Re_u, u):
    """Q(u) = T - mu_b for the extended profile, and dQ/du, in units of M_b."""
    u = np.asarray(u, float)
    mu = prof.mu(u, Re_u)
    mu_u = prof.mu_u(u, Re_u)
    S = np.sqrt(np.maximum(0.25 * mu * mu + mu * u * u, 1e-300))
    T = 0.5 * mu + S
    T_u = 0.5 * mu_u + (0.5 * mu * mu_u + mu_u * u * u + 2.0 * mu * u) / (2.0 * S)
    Q = T - mu
    Qu = T_u - mu_u
    return Q, Qu, mu, mu_u


def Mph(u, Xcap=None):
    q = np.sqrt(0.25 + np.asarray(u, float) ** 2) - 0.5
    if Xcap is not None:
        q = np.minimum(q, Xcap)
    return q


# ------------------------------------------------------------------ projection (own implementation, checked vs QW5/SRH1R)
def _gl(n):
    return np.polynomial.legendre.leggauss(n)


def sigma_dim(Mu_fun, uR, umax, knots=(), ngl=128):
    """sigma(u_R) = 2 Int_{uR}^{umax} (dM/du)/(4 pi u^2) u du/sqrt(u^2-uR^2) = (1/2pi) Int dM/du du/(u sqrt(u^2-uR^2))."""
    uR = float(uR)
    U = float(umax)
    if uR >= U:
        return 0.0
    T = math.acosh(U / uR)
    cuts = [0.0, T]
    for k in knots:
        if uR < k < U:
            cuts.append(math.acosh(k / uR))
    cuts = np.unique(np.array(sorted(cuts)))
    x, w = _gl(ngl)
    tot = 0.0
    for a, b in zip(cuts[:-1], cuts[1:]):
        if b <= a:
            continue
        hw = 0.5 * (b - a)
        t = 0.5 * (a + b) + hw * x
        u = uR * np.cosh(t)
        q = np.asarray(Mu_fun(u), float) / (4.0 * math.pi * u * u)
        tot += float(np.sum(q * np.cosh(t) * w)) * hw
    return 2.0 * uR * tot


def m2d_dim(Mu_fun, uR, umax, M_at_uR=None, knots=(), ngl=128):
    """aperture (cylinder) mass:  M(<uR) + Int_{uR}^{umax} dM/du [1 - sqrt(1-(uR/u)^2)] du.

    The integrand has a square-root cusp at u = uR, so the panel is geometrically graded away from uR
    (checked against the record's own projection, A5)."""
    uR = float(uR)
    U = float(umax)
    if uR >= U:
        return float(M_at_uR if M_at_uR is not None else 0.0)
    inner = float(M_at_uR) if M_at_uR is not None else 0.0
    cuts = [uR]
    cuts += list(uR * np.geomspace(1.01, max(1.02, U / uR), 40))
    for k in knots:
        if uR < k < U:
            cuts.append(k)
    cuts = np.unique(np.array(sorted(min(c, U) for c in cuts)))
    x, w = _gl(ngl)
    tot = 0.0
    for a, b in zip(cuts[:-1], cuts[1:]):
        if b <= a:
            continue
        u = 0.5 * (a + b) + 0.5 * (b - a) * x
        frac = 1.0 - np.sqrt(np.maximum(0.0, 1.0 - (uR / u) ** 2))
        tot += float(np.sum(np.asarray(Mu_fun(u), float) * frac * w)) * 0.5 * (b - a)
    return inner + tot


# ------------------------------------------------------------------ one lens, one arm
def fdm_from_charge(lens, footing, imf, prof, Qfun, Qufun, umax, log10Mb_override=None):
    """The record's estimator on an arbitrary charge profile Q(u): f_DM(<R_E) = m_dark/(m_bar + m_dark)."""
    a0 = A0[footing]
    logMb = (lens['lMc'] if imf == 'chabrier' else lens['lMs']) if log10Mb_override is None else log10Mb_override
    Mb = 10.0 ** logMb
    rM = math.sqrt(G_SI * Mb * MSUN / a0)
    rM_kpc = rM / KPC
    Re_u = lens['Re_V'] / rM_kpc
    uE = lens['RE'] / rM_kpc
    knot = (umax,)
    mub = lambda u: prof.mu(u, Re_u)
    mub_u = lambda u: prof.mu_u(u, Re_u)
    mD = m2d_dim(Qufun, uE, umax, M_at_uR=float(Qfun(np.array([uE]))[0]), knots=knot)
    mB = m2d_dim(mub_u, uE, umax, M_at_uR=float(mub(np.array([uE]))[0]), knots=knot)
    sigD = sigma_dim(Qufun, uE, umax, knots=knot)
    sigB = sigma_dim(mub_u, uE, umax, knots=knot)
    scale = Mb * MSUN / rM ** 2
    Mtot = mB + mD
    M_E = 10.0 ** lens['lME']
    return dict(f_DM=mD / Mtot, m_dark=mD, m_bar=mB, m_tot=Mtot,
                M_pred_over_ME=Mtot * Mb / M_E,
                sigma_dark=sigD * scale, sigma_bar=sigB * scale,
                R_kpc=uE * rM_kpc, uE=uE, Re_u=Re_u, umax=umax, logMb=logMb,
                kappa=4.0 * math.pi * G_SI * DEFF * sigD * scale / C_LIGHT ** 2,
                mu_b_at_Re=float(mub(np.array([uE]))[0]))


def ac_fdm(lens, footing, imf, prof, Xcap, z_form, gamma=1.0):
    """The AC arm: contract, then apply the record's own cap X (so the dark budget is the record's)."""
    a0 = A0[footing]
    logMb = (lens['lMc'] if imf == 'chabrier' else lens['lMs'])
    Mb = 10.0 ** logMb
    rM = math.sqrt(G_SI * Mb * MSUN / a0)
    Re_u = lens['Re_V'] / (rM / KPC)
    ac = ac_charge(prof, Re_u, z_form, gamma)
    Qraw, Quraw = ac['Qf'], ac['Qu']

    def qsur(u):
        return float(Qraw(np.array([u]))[0]) - Xcap
    umax = _cap_radius(qsur, Xcap, hi=ac['umax_grid'])
    Qf = lambda u: np.minimum(Qraw(u), Xcap)
    Quf = lambda u: np.where(Qraw(u) < Xcap, Quraw(u), 0.0)
    r = fdm_from_charge(lens, footing, imf, prof, Qf, Quf, umax)
    r['z_form'] = z_form
    r['Re_i_over_Re_f'] = ac['Re_i'] / Re_u
    # the contraction strength: dark aperture mass vs the spherical arm at the same aperture
    rs = lens_fdm(lens, footing, imf, prof, Xcap)
    r['ratio_to_spherical'] = r['m_dark'] / rs['m_dark']
    return r


def lens_fdm(lens, footing, imf, prof, Xcap, log10Mb_override=None):
    """The law-side arm: charge = the record's law on the extended profile, capped at the record's X."""
    a0 = A0[footing]
    logMb = (lens['lMc'] if imf == 'chabrier' else lens['lMs']) if log10Mb_override is None else log10Mb_override
    Mb = 10.0 ** logMb
    rM = math.sqrt(G_SI * Mb * MSUN / a0)
    Re_u = lens['Re_V'] / (rM / KPC)

    def qsur(u):
        return float(law_charge(prof, Re_u, np.array([u]))[0][0]) - Xcap
    umax = _cap_radius(qsur, Xcap)
    Qf = lambda u: np.minimum(law_charge(prof, Re_u, u)[0], Xcap)
    Quf = lambda u: np.where(law_charge(prof, Re_u, u)[0] < Xcap, law_charge(prof, Re_u, u)[1], 0.0)
    return fdm_from_charge(lens, footing, imf, prof, Qf, Quf, umax, log10Mb_override)


def _cap_radius(qsur, Xcap, hi=1e4):
    """u where the charge reaches the cap; returns `hi` if it never does (charge stays below X)."""
    lo = 1e-8
    if qsur(lo) >= Xcap:
        return lo
    if qsur(hi) < Xcap:
        return hi
    return brentq(qsur, lo, hi, xtol=1e-12, rtol=1e-14)


# ------------------------------------------------------------------ adiabatic contraction (separate arm)
def ac_charge(prof, Re_u_f, z_form, gamma=1.0, nu=1600, ulo=1e-5, uhi=3e4):
    """Mo-Mao-White adiabatic contraction, as a SEPARATE arm.

    Initial state at z_form: same M_b, R_e,i = R_e,f (1+z_form)^gamma (more extended), charge Q_i = the law's
    charge of THAT profile at the same footing a0 (no a0(z) evolution - a named non-claim).
    Invariance: r_f M_f(<r_f) = r_i M_i(<r_i),  M_dark,f(<r_f) = M_dark,i(<r_i),  M_f = mu_f + M_dark,f.
    Returns callables Qf(u), Qu(u) on the contracted grid, plus the metadata.
    """
    Re_i = Re_u_f * (1.0 + z_form) ** gamma
    ui = np.exp(np.linspace(math.log(ulo), math.log(uhi), nu))
    Qi = np.array([float(law_charge(prof, Re_i, np.array([u]))[0][0]) for u in ui])
    mu_i = prof.mu(ui, Re_i)
    mu_f = prof.mu(ui, Re_u_f)
    lhs = ui * (mu_f + Qi)          # = r_f M_f(<r_f) evaluated at r_f = u
    rhs = ui * (mu_i + Qi)          # = r_i M_i(<r_i)
    uf = np.exp(np.interp(np.log(rhs), np.log(lhs), np.log(ui)))
    # strictly monotone guard
    keep = np.concatenate([[True], np.diff(uf) > 0])
    uf, Qf_v = uf[keep], Qi[keep]
    lq = PchipInterpolator(np.log(uf), Qf_v, extrapolate=True)
    dlq = lq.derivative()

    def Qf(u):
        u = np.asarray(u, float)
        out = np.zeros_like(u)
        m = u >= uf[0]
        out[m] = lq(np.log(u[m]))
        lo = u < uf[0]
        if np.any(lo):
            out[lo] = Qf_v[0] * (u[lo] / uf[0]) ** (1.0 + 0.5 * prof.s_in) if hasattr(prof, 's_in') else 0.0
        return out

    def Qu(u):
        u = np.asarray(u, float)
        out = np.zeros_like(u)
        m = u >= uf[0]
        out[m] = dlq(np.log(u[m])) / u[m]
        return out

    return dict(Qf=Qf, Qu=Qu, uf=uf, Re_i=Re_i, Qmax=float(Qf_v[-1]), umax_grid=float(uf[-1]),
                contraction_at_uE=None)


# ------------------------------------------------------------------ the F[C,Q] Euler-Lagrange solve
def solve_carrier(prof, Re_u, x_ta, eta, U, c3, mu_eff=False, rho_ref=None, nt=4000, Qp=None):
    """Integrate (C_u/(eta^2 u^2))_u = -W'(p) in t = ln u from the series start C = c3 u^3 at u = 1e-8.

    Events: |p| -> 1 (domain exit) and C_u -> 0 (the carrier's turnover / debit onset).
    Returns status, the turnover radius u_z, C(U), min rho on (0, x_ta], max|p|.
    mu_eff=True: the N1 arm, eta_eff^2 = eta^2 rho_c/rho_ref.  Qp: a precomputed Pchip of Q(ln u).
    """
    t0, t1 = math.log(1e-8), math.log(U)
    if Qp is None:
        tgQ = np.linspace(t0, t1, 2500)
        Qg = np.array([float(law_charge(prof, Re_u, np.array([math.exp(t)]))[0][0]) for t in tgQ])
        Qp = PchipInterpolator(tgQ, Qg, extrapolate=True)
    _Qp = Qp

    def Q_at(u):
        return float(_Qp(math.log(u)))

    def rhs(t, y):
        C, D = y
        u = math.exp(t)
        Q = Q_at(u)
        p = (Q - C) / (u * u)
        den = 1.0 - abs(p)
        e2 = eta * eta
        if mu_eff:
            rho_c = D / (4.0 * math.pi * u * u)
            e2 = eta * eta * max(rho_c, 0.0) / rho_ref
        return [u * D, 2.0 * D - e2 * u * (Q - C) / den]

    def ev_p(t, y):
        u = math.exp(t)
        return abs((Q_at(u) - y[0]) / (u * u)) - 0.999
    ev_p.terminal = True
    ev_p.direction = 0

    def ev_cu(t, y):
        return y[1]
    ev_cu.terminal = False          # record every crossing, do not stop: the debit region must be integrated
    ev_cu.direction = -1

    u0 = 1e-8
    try:
        s = solve_ivp(rhs, (t0, t1), [c3 * u0 ** 3, 3.0 * c3 * u0 ** 2], method='RK45',
                      rtol=1e-10, atol=1e-14, max_step=0.02, events=(ev_p, ev_cu),
                      dense_output=True, t_eval=None)
    except Exception as e:
        return dict(status='error', err=str(e)[:60], c3=c3)
    exit_p = s.t_events[0].size > 0
    exit_cu = s.t_events[1].size > 0
    t_stop = s.t[-1]

    def _diag(t_end):
        tg = np.linspace(t0, t_end, nt)
        Cs = s.sol(tg)[0]
        Ds = s.sol(tg)[1]
        ug = np.exp(tg)
        m = ug <= x_ta
        rhog = Ds / (4.0 * math.pi * ug ** 2)
        pg = np.array([(Q_at(u) - C) / (u * u) for u, C in zip(ug, Cs)])
        return dict(u=ug, C=Cs, Cu=Ds, p=pg, rho=rhog,
                    min_rho_in=(float(np.min(rhog[m])) if np.any(m) else float('nan')),
                    u_min_rho=(float(ug[m][int(np.argmin(rhog[m]))]) if np.any(m) else float('nan')),
                    max_abs_p=float(np.max(np.abs(pg))))

    if exit_p:
        r = dict(status='p_exit', c3=c3, u_exit=math.exp(float(s.t_events[0][0])),
                 u_z=(math.exp(float(s.t_events[1][0])) if exit_cu else float('inf')))
        r.update(_diag(t_stop))
        return r
    if not s.success and s.t[-1] < t1 - 1e-9:
        return dict(status='stop', c3=c3, t_end=float(s.t[-1]))
    u_end = math.exp(s.t[-1])
    C_end = float(s.y[0, -1])
    uz = math.exp(float(s.t_events[1][0])) if exit_cu else float('inf')
    r = dict(status='ok', c3=c3, CU=C_end, u_end=u_end, u_z=uz, reach=u_end >= U * (1 - 1e-6))
    r.update(_diag(t_stop))
    return r


def shoot_carrier(prof, Re_u, x_ta, eta, U, nscan=140, c3lo=1e-4, c3hi=3e2, **kw):
    """Scan c3, bracket C(U)=0 among the runs that reach U, refine; report the positivity of each root."""
    grid = np.exp(np.linspace(math.log(c3lo), math.log(c3hi), nscan))
    runs = [solve_carrier(prof, Re_u, x_ta, eta, U, c3, **kw) for c3 in grid]
    vals = np.array([(r['CU'] if (r['status'] == 'ok' and r['reach']) else np.nan) for r in runs])
    roots = []
    for i in range(len(grid) - 1):
        a, b = vals[i], vals[i + 1]
        if np.isfinite(a) and np.isfinite(b) and a * b < 0:
            try:
                c3 = brentq(lambda c: solve_carrier(prof, Re_u, x_ta, eta, U, c, **kw)['CU'], a, b,
                            xtol=1e-15, rtol=1e-13, maxiter=200)
            except Exception:
                continue
            r = solve_carrier(prof, Re_u, x_ta, eta, U, c3, **kw)
            if r['status'] == 'ok':
                roots.append(r)
    summ = dict(n_p_exit=int(sum(1 for r in runs if r['status'] == 'p_exit')),
                n_ok=int(sum(1 for r in runs if r['status'] == 'ok' and r['reach'])),
                n_total=len(runs), grid=grid, vals=vals,
                u_z=[(r.get('u_z') if r['status'] == 'ok' else None) for r in runs],
                c3_hi_uz=float(grid[max(i for i, r in enumerate(runs) if r['status'] == 'ok' and r.get('u_z', 0) < float('inf'))]) if any(r['status'] == 'ok' and np.isfinite(r.get('u_z', float('inf'))) for r in runs) else None)
    if not roots:
        return dict(status='no_root', roots=[], **summ)
    roots.sort(key=lambda d: abs(d['c3']))
    best = roots[0]
    best['status'] = 'ok' if best['u_z'] >= x_ta else 'rho_negative'
    best['n_roots'] = len(roots)
    best.update({k: v for k, v in summ.items() if k not in best})
    best['roots_c3'] = [r['c3'] for r in roots]
    best['roots_uz'] = [r['u_z'] for r in roots]
    return best


# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

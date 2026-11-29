"""QSG3 library: the clock's central fold as a black-hole seed (H-FOLD, NOT ADOPTED candidate).

Units kpc, km/s, Msun; time unit kpc/(km/s) = 0.977792 Gyr. Cosmo class, smoothstep and constants are copied from
fable52_push/COL1_clock_collapse/col1_lib.py (COL1's folder is not imported, so nothing is written there).
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
"""
import json, math, sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.special import elliprd, erfc

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'a0kit'))
import a0kit  # noqa: E402

G = 4.30091e-6                 # kpc (km/s)^2 / Msun
K = 4 * math.pi * G
TU = 0.977792                  # Gyr per kpc/(km/s)
KPC_M = 3.0857e19
C_KMS = 299792.458
PI = math.pi
FOOTINGS = ('canonical', 'alt')
A0_SI = a0kit.footings()       # m/s^2


def a0_kpc(f):
    """a0 in (km/s)^2/kpc."""
    return A0_SI[f] * KPC_M / 1e6


def smoothstep(x):
    x = np.clip(x, 0.0, 1.0)
    return x * x * (3 - 2 * x)


def fitpars(f):
    d = json.load(open(REPO / 'closure_2026_11_07' / 'F1A_primary_cmb_audit' / 'parts' / f'fit_B2_{f}_cold.json'))
    return d['pars']


def kd1_setting(f):
    k = json.load(open(REPO / 'closure_2026_11_06' / 'KD1_unpinned_kq_dust' / 'kd1.json'))
    return k['footings'][f]['setting']


class Cosmo:
    """Flat background (copied from col1_lib.Cosmo); omega_d is the cold share."""

    def __init__(self, h, omega_d, omega_b, lnA=None, ns=None):
        self.h = h
        self.H0 = 0.1 * h                        # km/s/kpc
        self.Om_d = omega_d / h ** 2
        self.Om_b = omega_b / h ** 2
        self.Om = self.Om_d + self.Om_b
        self.OL = 1 - self.Om
        self.rhoc0 = 3 * self.H0 ** 2 / (8 * PI * G)   # Msun/kpc^3
        self.nbar0 = self.Om_d * self.rhoc0
        self.rhob0 = self.Om_b * self.rhoc0
        self.rhom0 = self.Om * self.rhoc0
        self.fb = omega_b / (omega_b + omega_d)
        self.lnA, self.ns = lnA, ns
        aa = np.logspace(-4, 0.05, 6001)
        Ha = self.H0 * np.sqrt(self.Om * aa ** -3 + self.OL)
        f = 1 / (aa * Ha)
        tt = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(aa))])
        tt += (2.0 / 3.0) / (self.H0 * math.sqrt(self.Om)) * aa[0] ** 1.5
        self.aa, self.tt = aa, tt
        self.la, self.lt = np.log(aa), np.log(tt)
        # growth D(a) -> a in the matter era (exact for flat LCDM-like background)
        E = lambda a: math.sqrt(self.Om * a ** -3 + self.OL)
        ag = np.logspace(-4, 0.02, 2001)
        integ = (ag * np.sqrt(self.Om * ag ** -3 + self.OL)) ** -3
        I = np.concatenate([[ag[0] ** 2.5 / (2.5 * self.Om ** 1.5)], np.zeros(len(ag) - 1)])
        I[1:] = I[0] + np.cumsum(0.5 * (integ[1:] + integ[:-1]) * np.diff(ag))
        self.ag = ag
        self.Dg = 2.5 * self.Om * np.sqrt(self.Om * ag ** -3 + self.OL) * I
        self.lDg = np.log(self.Dg)

    @classmethod
    def from_fit(cls, f):
        p = fitpars(f)
        return cls(p['h'], p['oc'], p['ob'], p['lnA'], p['ns'])

    @classmethod
    def from_kd1(cls, f):
        s = kd1_setting(f)
        return cls(s['h'], s['omega_d'], s['omega_b'])

    def t_of_a(self, a):
        return float(np.exp(np.interp(math.log(a), self.la, self.lt)))

    def a_of_t(self, t):
        return float(np.exp(np.interp(math.log(t), self.lt, self.la)))

    def H_of_a(self, a):
        return self.H0 * math.sqrt(self.Om * a ** -3 + self.OL)

    def D(self, a):
        return float(np.exp(np.interp(math.log(a), np.log(self.ag), self.lDg)))

    def a_of_D(self, D):
        return float(np.exp(np.interp(math.log(D), self.lDg, np.log(self.ag))))

    def fgrowth(self, a):
        e = 1e-3
        return (math.log(self.D(a * (1 + e))) - math.log(self.D(a * (1 - e)))) / (math.log(1 + e) - math.log(1 - e))

    def rhom(self, z):
        return self.rhom0 * (1 + z) ** 3

    def R178(self, M, z):
        return (3 * M / (4 * PI * 178.0 * self.rhom(z))) ** (1 / 3)

    # ---------------- linear spectrum (per unit D; D -> a in the matter era) ----------------
    def spectrum(self):
        if hasattr(self, '_lk'):
            return self._lk, self._D2
        h = self.h
        k = np.logspace(-5, 5, 6001)                     # 1/Mpc
        Gam = self.Om * h * math.exp(-self.Om_b - math.sqrt(2 * h) * self.Om_b / self.Om)   # Sugiyama (FROM MEMORY)
        q = k / h / Gam
        T = np.log(1 + 2.34 * q) / (2.34 * q) * (1 + 3.89 * q + (16.1 * q) ** 2 + (5.46 * q) ** 3 + (6.71 * q) ** 4) ** -0.25
        As = math.exp(self.lnA) * 1e-10
        H0M = h / 2997.92458                             # 1/Mpc
        D2 = (4 / 25) * As * (k / 0.05) ** (self.ns - 1) * (k / H0M) ** 4 * T ** 2 / self.Om ** 2
        self._lk, self._D2 = np.log(k), D2
        return self._lk, D2

    def rhom0_Mpc(self):
        return self.rhom0 * 1e9                          # Msun / Mpc^3

    def sigma_th(self, M, a=None):
        """Top-hat sigma per unit D (a None) or at scale factor a."""
        lk, D2 = self.spectrum(); k = np.exp(lk)
        R = (3 * M / (4 * PI * self.rhom0_Mpc())) ** (1 / 3)
        x = k * R
        W = 3 * (np.sin(x) - x * np.cos(x)) / x ** 3
        s = math.sqrt(np.trapz(D2 * W * W, lk))
        return s if a is None else s * self.D(a)

    def sigma8(self):
        lk, D2 = self.spectrum(); k = np.exp(lk)
        R = 8 / self.h; x = k * R
        W = 3 * (np.sin(x) - x * np.cos(x)) / x ** 3
        return math.sqrt(np.trapz(D2 * W * W, lk)) * self.D(1.0)

    def gauss_moments(self, M):
        """Gaussian filter of mass M = (2 pi)^1.5 rho R_G^3: sigma_0..2 per unit D (Mpc units), gamma, R_G, R_*."""
        lk, D2 = self.spectrum(); k = np.exp(lk)
        RG = (M / ((2 * PI) ** 1.5 * self.rhom0_Mpc())) ** (1 / 3)
        W2 = np.exp(-(k * RG) ** 2)
        s = [math.sqrt(np.trapz(D2 * W2 * k ** (2 * j), lk)) for j in range(3)]
        gam = s[1] ** 2 / (s[0] * s[2])
        return {'s0': s[0], 's1': s[1], 's2': s[2], 'gamma': gam, 'RG': RG, 'Rstar': math.sqrt(3) * s[1] / s[2]}

    def xi_pair(self, M, r):
        """xi(r) and lap xi(r) of the Gaussian-filtered field (per unit D^2), r in Mpc (array)."""
        lk, D2 = self.spectrum(); k = np.exp(lk)
        RG = (M / ((2 * PI) ** 1.5 * self.rhom0_Mpc())) ** (1 / 3)
        W2 = np.exp(-(k * RG) ** 2)
        kr = np.outer(np.atleast_1d(r), k)
        sinc = np.where(kr > 0, np.sin(kr) / np.where(kr > 0, kr, 1), 1.0)
        xi = np.trapz(D2 * W2 * sinc, lk, axis=1)
        lxi = -np.trapz(D2 * W2 * k * k * sinc, lk, axis=1)
        return xi, lxi

    def ps_n_above(self, Mmin, a, Mmax=1e16):
        """Press-Schechter comoving number density of haloes above Mmin (per Mpc^3) at scale factor a."""
        lM = np.linspace(math.log(Mmin), math.log(Mmax), 300)
        M = np.exp(lM)
        sig = np.array([self.sigma_th(m) for m in M]) * self.D(a)
        dls = np.gradient(np.log(sig), lM)
        nu = 1.686 / sig
        dn_dlnM = math.sqrt(2 / PI) * self.rhom0_Mpc() / M * nu * np.abs(dls) * np.exp(-nu * nu / 2)
        return float(np.trapz(dn_dlnM, lM))

    def ps_fcoll(self, Mmin, a):
        return float(erfc(1.686 / (math.sqrt(2) * self.sigma_th(Mmin) * self.D(a))))


# ---------------- peaks (BBKS weighting) ----------------

def sym_cov(c):
    """Covariance of the 6 independent components (11,22,33,12,13,23) of an isotropic symmetric tensor pair with
    <A_ij B_kl> = (c/15)(d_ij d_kl + d_ik d_jl + d_il d_jk)."""
    S = np.zeros((6, 6))
    for i in range(3):
        for j in range(3):
            S[i, j] = c * (3 if i == j else 1) / 15
    for i in range(3, 6):
        S[i, i] = c / 15
    return S


def sample_peaks(nu, gam, n, rng):
    """Joint Gaussian (delta/s0, H/s2, T/s0) conditioned on delta = nu; returns H (n,3,3), T (n,3,3), weights |det H|
    (zero unless -H is positive definite)."""
    S = np.zeros((13, 13))
    S[0, 0] = 1.0
    for i in range(3):
        S[0, 1 + i] = S[1 + i, 0] = -gam / 3
        S[0, 7 + i] = S[7 + i, 0] = 1 / 3
    S[1:7, 1:7] = sym_cov(1.0)
    S[7:13, 7:13] = sym_cov(1.0)
    S[1:7, 7:13] = sym_cov(-gam)
    S[7:13, 1:7] = sym_cov(-gam)
    mu = S[1:, 0] * nu
    C = S[1:, 1:] - np.outer(S[1:, 0], S[0, 1:])
    w, V = np.linalg.eigh(C)
    w = np.clip(w, 0, None)
    z = rng.standard_normal((n, 12)) * np.sqrt(w)
    with np.errstate(all='ignore'):          # macOS Accelerate matmul raises spurious FP flags; checked finite below
        y = mu + z @ V.T
    assert np.isfinite(y).all()

    def mat(v):
        M = np.zeros((len(v), 3, 3))
        M[:, 0, 0], M[:, 1, 1], M[:, 2, 2] = v[:, 0], v[:, 1], v[:, 2]
        M[:, 0, 1] = M[:, 1, 0] = v[:, 3]
        M[:, 0, 2] = M[:, 2, 0] = v[:, 4]
        M[:, 1, 2] = M[:, 2, 1] = v[:, 5]
        return M
    H = mat(y[:, 0:6]); T = mat(y[:, 6:12])
    lam = np.linalg.eigvalsh(-H)
    wt = np.where(lam.min(axis=1) > 0, np.abs(np.prod(lam, axis=1)), 0.0)
    return H, T, wt


def shape_ep(H):
    """BBKS e, p, x from the eigenvalues of -H (normalised by sigma_2)."""
    lam = np.sort(np.linalg.eigvalsh(-H), axis=1)[:, ::-1]     # l1 >= l2 >= l3
    x = lam.sum(axis=1)
    e = (lam[:, 0] - lam[:, 2]) / (2 * x)
    p = (lam[:, 0] - 2 * lam[:, 1] + lam[:, 2]) / (2 * x)
    return e, p, x


def wquant(v, w, q):
    o = np.argsort(v); c = np.cumsum(w[o]); c /= c[-1]
    return float(np.interp(q, c, v[o]))


def ellipsoid_A(a):
    """Chandrasekhar index symbols A_i of a homogeneous ellipsoid: force_i = -2 pi G rho A_i x_i; sum A_i = 2."""
    a1, a2, a3 = a
    p = a1 * a2 * a3 * 2 / 3
    return np.array([p * elliprd(a2 ** 2, a3 ** 2, a1 ** 2), p * elliprd(a1 ** 2, a3 ** 2, a2 ** 2),
                     p * elliprd(a1 ** 2, a2 ** 2, a3 ** 2)])


# ---------------- systems ----------------

class System:
    """Baryon core (M_b, r_b) appearing at z_c (smoothstep ramp over its free-fall time) in a uniform clock in Hubble
    flow. profile: 'U' uniform, 'P' Plummer (scale r_b), 'B' BBKS shell-freeze (b supplied)."""

    def __init__(self, cos, Mb, zc, s, profile='U', b=None):
        self.cos, self.Mb, self.zc, self.s, self.profile = cos, Mb, zc, s, profile
        self.Mh = Mb / cos.fb
        self.rb = s * cos.R178(self.Mh, zc)
        if profile == 'U':
            self.rhoc = Mb / (4 * PI / 3 * self.rb ** 3); self.b = 0.0
        elif profile == 'P':
            self.rhoc = 3 * Mb / (4 * PI * self.rb ** 3); self.b = -2.5 / self.rb ** 2
        elif profile == 'B':
            self.rhoc = Mb / (4 * PI / 3 * self.rb ** 3); self.b = b
        self.ai = 1 / (1 + zc)
        self.ti = cos.t_of_a(self.ai)
        self.tramp = 0.5 * PI * math.sqrt(self.rb ** 3 / (2 * G * Mb))
        self.nbar_i = cos.nbar0 * (1 + zc) ** 3
        self.vc = math.sqrt(G * Mb / self.rb)
        self.phi0 = (1.5 if profile != 'P' else 1.0) * G * Mb / self.rb

    def ramp(self, t):
        return float(smoothstep((t - self.ti) / self.tramp))

    def w_bg2(self, t):
        a = self.cos.a_of_t(t)
        return (4 * PI / 3) * G * (self.cos.rhob0 + self.cos.nbar0) * a ** -3 - self.cos.OL * self.cos.H0 ** 2

    def w_core2(self, t):
        return self.ramp(t) * (4 * PI / 3) * G * self.rhoc

    def kappa(self, t):
        """Cubic force coefficient: force = -w^2 r - kappa r^3, from rho = rho_c (1 + b r^2)."""
        return self.ramp(t) * (4 * PI / 5) * G * self.rhoc * self.b

    def focus(self, t_end_factor=6.0):
        """Variational equations: r = A f + A^3 g. Returns t_f (first zero of f), f_max before t_f, g(t_f), f'(t_f),
        h(t_f) (the response to a unit initial velocity), and dense solution."""
        H = self.cos.H_of_a(self.ai)
        tff = self.tramp

        def rhs(t, y):
            f, fp, g, gp, h, hp = y
            w2 = self.w_core2(t) + self.w_bg2(t)
            k = self.kappa(t)
            return [fp, -w2 * f, gp, -w2 * g - k * f ** 3, hp, -w2 * h]
        ev = lambda t, y: y[0]; ev.terminal = True; ev.direction = -1
        sol = solve_ivp(rhs, (self.ti, self.ti + t_end_factor * tff + 5.0), [1.0, H, 0.0, 0.0, 0.0, 1.0], events=ev,
                        rtol=1e-11, atol=1e-14, dense_output=True, max_step=tff / 50)
        if not len(sol.t_events[0]):
            return None
        tf = sol.t_events[0][0]
        yf = sol.y_events[0][0]
        tt = np.linspace(self.ti, tf, 4001)
        fmax = float(sol.sol(tt)[0].max())
        return {'tf': tf, 'dt_focus_gyr': (tf - self.ti) * TU, 'fmax': fmax, 'g': float(yf[2]), 'fp': float(yf[1]),
                'h': float(yf[4]), 'sol': sol}

    def naive_mass(self, r, fo):
        """V-naive clock mass inside r at the best time near the focus (spherical): point focus for U; else the
        band-and-core count from r = A f + A^3 g: (4 pi/3) n r/|g| at t_f, 2 pi n r/|g| from the band at other times;
        their sum (10 pi/3) n r/|g| is used (generous), capped by the harmonic-region clock mass."""
        RL = self.rb / fo['fmax']
        Mharm = (4 * PI / 3) * self.nbar_i * RL ** 3
        if self.b == 0.0:
            return np.full_like(np.atleast_1d(r), Mharm, dtype=float), Mharm
        m = (10 * PI / 3) * self.nbar_i * np.atleast_1d(r) / abs(fo['g'])
        return np.minimum(m, Mharm), Mharm

    def matrix_focus(self, Avec, V, Dshear, t_end_factor=3.0):
        """Clock map x = F(t) X in a homogeneous-ellipsoid core (axes V, index symbols Avec) plus the isotropic
        background: F'' = -Omega F, F(t_i) = 1, F'(t_i) = H + Dshear. Dense solution of the 9 entries of F."""
        H = self.cos.H_of_a(self.ai)
        Oc = 2 * PI * G * self.rhoc * (V @ np.diag(Avec) @ V.T)
        I3 = np.eye(3)

        def rhs(t, y):
            F = y[:9].reshape(3, 3); Fp = y[9:].reshape(3, 3)
            Om = self.ramp(t) * Oc + self.w_bg2(t) * I3
            return np.concatenate([Fp.ravel(), (-Om @ F).ravel()])
        y0 = np.concatenate([I3.ravel(), (H * I3 + Dshear).ravel()])
        fo = self.focus()
        t1 = self.ti + t_end_factor * (fo['tf'] - self.ti)
        sol = solve_ivp(rhs, (self.ti, t1), y0, rtol=1e-10, atol=1e-13, dense_output=True,
                        max_step=(fo['tf'] - self.ti) / 200)
        return sol, fo

    def ceiling(self, r, f, mu_Mpc):
        """V-action ceiling: polarization (flux cap) + dust energy ceiling."""
        r = np.atleast_1d(r)
        a0 = a0_kpc(f)
        Minf = self.Mb * self.cos.Om_d / self.cos.Om_b
        emax = self.phi0 + G * Minf / self.rb
        mu = mu_Mpc / 1000.0
        Md = np.minimum(np.sqrt(2 * mu * mu * (4 * PI / 3) * r ** 3 * Minf * emax / K), Minf)
        return a0 * r * r / G + Md, a0 * r * r / G, Md, Minf


def hole_test(deliver, NS, Mmin=1e4, Mmax=None):
    """Does some M >= Mmin fit inside N_S Schwarzschild radii: deliver(R) >= M at R = 2 N_S G M / c^2?
    deliver: callable R(kpc) -> mass. Returns (survives, best M found, max deliver/M ratio)."""
    M = np.logspace(0, 30, 3001)
    if Mmax is not None:
        M = M[M <= Mmax] if (M <= Mmax).any() else M[:1]
    R = 2 * NS * G * M / C_KMS ** 2
    d = deliver(R)
    ok = (d >= M) & (M >= Mmin)
    ratio = d / M
    sel = M >= Mmin
    return bool(ok.any()), (float(M[ok].max()) if ok.any() else 0.0), (float(ratio[sel].max()) if sel.any() else 0.0)


def mcrit(deliver, NS):
    """Smallest M with deliver(2 N_S G M / c^2) >= M (scan 1 .. 1e30 Msun); inf if none."""
    M = np.logspace(0, 30, 3001)
    R = 2 * NS * G * M / C_KMS ** 2
    ok = deliver(R) >= M
    return float(M[ok].min()) if ok.any() else float('inf')


T_EDD_GYR = None


def t_edd_gyr():
    sigT = 6.6524587e-29; c = 2.99792458e8; Gsi = 6.67430e-11; mp = 1.67262192e-27
    return sigT * c / (4 * PI * Gsi * mp) / 3.15576e16


def grow(Mseed, t0_gyr, t1_gyr, duty, eps=0.1):
    return Mseed * math.exp(duty * (1 - eps) / eps * max(t1_gyr - t0_gyr, 0.0) / t_edd_gyr())

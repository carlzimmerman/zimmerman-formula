"""MFG1, blind second program: friction from an explicit Chandrasekhar integral, slow change of whole orbits.

Information only: adopts nothing. kappa = 1/2, 5.41 and L* are FITTED. See PLAN.md.

Units inside: G = 1, stars' mass = 1, projected half-light radius = 1.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import gamma, gammainc

np.seterr(divide="ignore", over="ignore", invalid="ignore", under="ignore")

G = 4.30091e-6            # kpc (km/s)^2 / Msun
KMS2KPC = 3.0856776e13    # m/s^2 -> (km/s)^2/kpc
GYR = 0.9777922           # kpc/(km/s) in Gyr
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
RH = 0.004                # kpc, half-mass radius of a star cluster
S_GRID = np.array([1.0, 1.5, 2.0, 3.0, 4.5, 6.5])
T_OUT = np.array([6.7, 10.0, 15.0])   # Gyr: friction x 0.67, 1, 1.5 are the same as these times
WORLDS = ("L", "H", "S")
SQ8PI2 = np.sqrt(8.0) * np.pi ** 2

PLANT_FAST = False        # planted error P1: all material counts, also the fast part
PLANT_NOPERIOD = False    # planted error P2: orbits weighted without their radial period

X_EDGES = np.exp(np.linspace(np.log(0.01), np.log(60.0), 97))


def sersic_b(n):
    return brentq(lambda b: gammainc(2 * n, b) - 0.5, 0.05, 20)


def sersic_density(r, n, re=1.0):
    """Exact deprojection of a Sersic law of unit mass and half-light radius re (Abel integral, u = sqrt(R^2 - r^2))."""
    b = sersic_b(n)
    norm = 2 * np.pi * n * b ** (-2 * n) * gamma(2 * n)
    lu = np.linspace(np.log(1e-8), np.log(80.0), 900)
    u = np.exp(lu)
    x = np.asarray(r)[:, None] / re
    R = np.sqrt(x ** 2 + u ** 2)
    integrand = (b / n) * R ** (1 / n - 2) * np.exp(-b * R ** (1 / n)) * u
    return np.trapz(integrand, lu, axis=1) / np.pi / norm / re ** 3


def sersic_cum(x, n, re=1.0):
    return gammainc(2 * n, sersic_b(n) * (np.asarray(x) / re) ** (1 / n))


def nu_K(y):
    """nu = g/gN of g^2/(a0+g) = gN and K = dln nu/dln y, y = gN/a0."""
    y = np.maximum(y, 1e-300)
    root = np.sqrt(0.25 + 1.0 / y)
    nu = 0.5 + root
    return nu, -(1.0 / y) / (2.0 * nu * root)


def cumtrap(f, x):
    out = np.zeros_like(f)
    out[1:] = np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(x))
    return out


class Shape:
    """Potential, densities and phase-space densities of one galaxy; depends only on a0' = a0 Re^2/(G M) and the Sersic index."""

    def __init__(self, a0p, n=0.8, sis=False):
        self.a0p, self.n = a0p, n
        lr = np.linspace(np.log(1e-4), np.log(400.0), 800)
        r = np.exp(lr)
        if sis:                       # singular isothermal sphere with vc = 1, for a known answer
            rho_s = 1.0 / (4 * np.pi * r ** 2)
            gN = g = 1.0 / r
            rho_h = np.zeros_like(r)
        else:
            rho_s = sersic_density(r, n)
            M = 4 * np.pi * cumtrap(rho_s * r ** 3, lr) + 4 * np.pi / 3 * rho_s[0] * r[0] ** 3
            M /= M[-1]
            gN = M / r ** 2
            g = 0.5 * (gN + np.sqrt(gN ** 2 + 4 * a0p * gN))
            Mh = r ** 2 * (g - gN)
            rho_h = np.gradient(Mh, lr) / (4 * np.pi * r ** 3)
        self.lr, self.r, self.gN, self.g = lr, r, gN, g
        phi = cumtrap(g * r, lr)
        self.psi = phi[-1] - phi
        self.Phi = CubicSpline(lr, phi - phi[-1])
        self.lng = CubicSpline(lr, np.log(g))
        self.taper = np.exp(-(r / 120.0) ** 2)
        fine = np.where((r > 0.7) & (r < 12.0))[0]            # the stars' density falls steeply here
        self.idx = np.unique(np.r_[np.arange(0, 800, 4), fine, 799])
        self.edges = self.psi[self.idx][::-1]           # rising energy, edges[0] = 0
        self.rho = {"star": rho_s, "all": rho_s + rho_h}
        self.rho_h = rho_h
        self.f, self.sig, self.gam = {}, {}, {}
        for k in (("star",) if sis else ("star", "all")):
            self.f[k] = self.eddington(self.rho[k] * self.taper)
            i2 = self.moment(self.f[k], self.psi, 2 * self.psi, 2)
            i4 = self.moment(self.f[k], self.psi, 2 * self.psi, 4)
            s2 = np.maximum(i4 / np.maximum(i2, 1e-300) / 3.0, 1e-12)
            self.sig[k] = s2
            self.gam[k] = -np.gradient(np.log(np.maximum(self.rho[k], 1e-280)), lr)
        self.orbits()

    def eddington(self, rho):
        e = self.edges
        q = rho[self.idx][::-1]
        slope = np.diff(q) / np.diff(e)
        d = e[:, None] - e[None, :]
        root = np.sqrt(np.maximum(d, 0.0))
        F = np.sum(slope[None, :] * 2 * (root[:, :-1] - root[:, 1:]), axis=1) / SQ8PI2
        return np.diff(F) / np.diff(e)

    def moment(self, f, psi_r, v2, n):
        """Integral of u^n f(psi_r - u^2/2) du from 0 to v, exact for f constant between the edges."""
        e = self.edges
        psi_r = np.asarray(psi_r)[..., None]
        v2 = np.asarray(v2)[..., None]
        U = np.clip(2 * (psi_r - e), 0.0, v2)
        P = U ** ((n + 1) / 2.0) / (n + 1)
        return np.sum(f * (P[..., :-1] - P[..., 1:]), axis=-1)

    def Hn(self, kind, r_psi, v2):
        """H_n = Integral_0^1 c^n f(v c) dc for n = 2, 4, 6."""
        f = self.f[kind]
        v2 = np.maximum(v2, 1e-8)
        v = np.sqrt(v2)
        e = self.edges
        U = np.clip(2 * (np.asarray(r_psi)[..., None] - e), 0.0, np.asarray(v2)[..., None])
        s = np.sqrt(U)
        out = []
        P = s * U                      # u^3
        for n in (2, 4, 6):
            out.append(((P[..., :-1] - P[..., 1:]) @ f) / (n + 1) / v ** (n + 1))
            P = P * U
        if PLANT_FAST:                 # wrong on purpose: replace N(<v) by all of the material
            tot = self.moment(f, r_psi, 2 * np.asarray(r_psi), 2)
            fac = tot / v ** 3 / np.maximum(out[0], 1e-300)
            out = [o * fac for o in out]
        return out

    def orbits(self, nrc=60, nq=24):
        self.lrc = np.linspace(np.log(0.005), np.log(110.0), nrc)
        self.kap = np.array([0.02, 0.1, 0.2, 0.32, 0.45, 0.58, 0.7, 0.81, 0.9, 0.96, 0.999])
        g = np.exp(self.lng(self.lrc))
        rc = np.exp(self.lrc)
        vc2 = rc * g
        self.sg_c = self.lng(self.lrc, 1)
        self.Ec = self.Phi(self.lrc) + 0.5 * vc2
        self.Jc = rc * np.sqrt(vc2)
        self.dE = vc2 * (1 + 0.5 * (1 + self.sg_c))          # dE/dln rc
        self.dlnJ = 1 + 0.5 * (1 + self.sg_c)                # dln Jc/dln rc
        E = self.Ec[:, None] * np.ones(len(self.kap))
        J = self.Jc[:, None] * self.kap
        vr2 = lambda l: 2 * (E - self.Phi(l)) - J ** 2 * np.exp(-2 * l)
        l0 = self.lrc[:, None] * np.ones(len(self.kap))
        lo, hi = l0 - 9.0, l0.copy()                         # inner turning point
        lo = np.maximum(lo, self.lr[0])
        for _ in range(45):
            mid = 0.5 * (lo + hi)
            neg = vr2(mid) < 0
            lo, hi = np.where(neg, mid, lo), np.where(neg, hi, mid)
        lp = 0.5 * (lo + hi)
        lo, hi = l0.copy(), np.minimum(l0 + 1.5, self.lr[-1])
        for _ in range(45):
            mid = 0.5 * (lo + hi)
            neg = vr2(mid) < 0
            lo, hi = np.where(neg, lo, mid), np.where(neg, mid, hi)
        la = 0.5 * (lo + hi)
        rp, ra = np.exp(lp), np.exp(la)
        th = (np.arange(nq) + 0.5) * np.pi / nq
        rn = 0.5 * (ra + rp)[..., None] - 0.5 * (ra - rp)[..., None] * np.cos(th)
        ln = np.log(rn)
        v2 = 2 * (E[..., None] - self.Phi(ln))
        vt2 = J[..., None] ** 2 / rn ** 2
        w2 = np.maximum(v2 - vt2, 1e-14 * v2)
        dt = 0.5 * (ra - rp)[..., None] * np.sin(th) / np.sqrt(w2) * np.pi / nq
        self.Tr = 2 * dt.sum(-1)
        self.w = dt / dt.sum(-1, keepdims=True)
        self.rn, self.ln, self.v2, self.C = rn, ln, v2, np.sqrt(np.clip(1 - vt2 / v2, 0, 1))
        self.lnra = la
        psi_r = -self.Phi(ln)
        self.H = {k: self.Hn(k, psi_r, v2) for k in self.f}
        # chance that an orbit is seen inside each projected edge
        z = X_EDGES
        rr = rn[..., None]
        inside = 1 - np.sqrt(np.clip(1 - (z / rr) ** 2, 0, 1))
        self.seen = np.einsum("ijk,ijkx->ijx", self.w, inside)

    # ---- start distribution ----
    def starts(self, s_list=S_GRID, nr=56, nk=7):
        gl, gw = np.polynomial.legendre.leggauss(nk)
        k = 0.5 * (gl + 1)
        k = np.clip(k, self.kap[0], self.kap[-1])
        l = np.linspace(np.log(0.01), np.log(100.0), nr)
        L, K = np.meshgrid(l, k, indexing="ij")
        W = np.zeros((len(s_list), nr, nk))
        Jc = np.interp(l, self.lrc, self.Jc)
        dE = np.interp(l, self.lrc, self.dE)
        eps = -np.interp(l, self.lrc, self.Ec)
        Tr = self.bilin(self.Tr, L, K)
        if PLANT_NOPERIOD:
            Tr = np.ones_like(Tr)
        ce = 0.5 * (self.edges[1:] + self.edges[:-1])
        for i, s in enumerate(s_list):
            f = self.eddington(sersic_density(self.r, 1.0, s) * self.taper)
            fe = np.interp(eps, ce, f)
            W[i] = np.maximum(fe, 0)[:, None] * (Jc ** 2 * dE)[:, None] * K * Tr * gw
            W[i] /= W[i].sum()
        return L.ravel(), K.ravel(), W.reshape(len(s_list), -1)

    def index(self, l, k):
        a = np.clip((l - self.lrc[0]) / (self.lrc[1] - self.lrc[0]), 0, len(self.lrc) - 1.000001)
        b = np.clip(np.interp(k, self.kap, np.arange(len(self.kap))), 0, len(self.kap) - 1.000001)
        i, j = a.astype(int), b.astype(int)
        return i, j, a - i, b - j

    def bilin(self, T, l, k):
        i, j, a, b = self.index(l, k)
        return (1 - a) * ((1 - b) * T[i, j] + b * T[i, j + 1]) + a * ((1 - b) * T[i + 1, j] + b * T[i + 1, j + 1])


GLX, GLW = np.polynomial.legendre.leggauss(8)
GLX, GLW = 0.5 * (GLX + 1), 0.5 * GLW


def coulomb(sh, world, mu, rh, r, l, v2, stall="main", fixed=None):
    """A0, A1, A2: the Coulomb integral carrying E^2 = nu^2 (1 + K c^2)^2 = sum A_j c^(2j); stalling included."""
    kind = "all" if world == "H" else "star"
    if fixed is not None:
        return np.full_like(r, fixed), 0.0, 0.0
    gam = np.interp(l, sh.lr, sh.gam[kind])
    s2 = np.interp(l, sh.lr, sh.sig[kind])
    bmax = r / np.maximum(gam, 1.0)
    bmin = np.maximum(rh, mu / (v2 + s2))
    lnL = 0.5 * np.log1p((bmax / bmin) ** 2)
    Et = 1.0
    if world == "L":
        yg = np.interp(l, sh.lr, sh.gN) / sh.a0p
        t = lnL[..., None] * GLX
        b2 = bmin[..., None] ** 2 * np.expm1(2 * t)
        yi2 = (mu / np.maximum(b2, 1e-30) / sh.a0p) ** 2
        y2 = yg[..., None] ** 2 + yi2
        nu, K = nu_K(np.sqrt(y2))
        K = K * yg[..., None] ** 2 / y2
        w = lnL[..., None] * GLW * nu ** 2
        A0, A1, A2 = w.sum(-1), (2 * w * K).sum(-1), (w * K ** 2).sum(-1)
        Et = nu_K(np.sqrt(yg ** 2 + (mu / r ** 2 / sh.a0p) ** 2))[0]
    else:
        A0, A1, A2 = lnL, 0.0, 0.0
    if stall != "none":
        sg = sh.lng(l, 1)
        x3 = mu * Et / (r ** 2 * np.exp(sh.lng(l)) * np.maximum(1 - sg, 0.05))
        q = x3 ** 2 / (1 + x3 ** 2)
        wgt = 1.0 if stall == "full" else 1 - np.clip(gam, 0, 1)
        T = 1 - wgt * q
        A0, A1, A2 = A0 * T, A1 * T, A2 * T
    return A0, A1, A2


def drag(mu, A, H, v2, C):
    """a = -(apar v^ + aperp e), e = direction of the pull across v. C = v^.r^."""
    H2, H4, H6 = H
    A0, A1, A2 = A
    S2 = 1 - C ** 2
    pre = 2 * mu * 8 * np.pi ** 2 * np.sqrt(v2)
    par = A0 * H2
    per = 0.0
    if not np.isscalar(A1):
        S = np.sqrt(S2)
        d24, d46, q4 = H2 - H4, H4 - H6, H2 - 2 * H4 + H6
        par = par + A1 * (C ** 2 * H4 + 0.5 * S2 * d24) + A2 * (C ** 4 * H6 + 3 * C ** 2 * S2 * d46 + 0.375 * S2 ** 2 * q4)
        per = A1 * C * S * d24 + A2 * (2 * C ** 3 * S * d46 + 1.5 * C * S * S2 * q4)
    return pre * par, pre * per


def orbit_rates(sh, world, mu, rh, stall="main", fixed=None):
    """ln Gamma, Gamma = -dln rc/dt, and beta = dkappa/dln rc on the orbit grid."""
    kind = "all" if world == "H" else "star"
    A = coulomb(sh, world, mu, rh, sh.rn, sh.ln, sh.v2, stall, fixed)
    apar, aper = drag(mu, A, sh.H[kind], sh.v2, sh.C)
    v = np.sqrt(sh.v2)
    S = np.sqrt(1 - sh.C ** 2)
    dE = -(sh.w * apar * v).sum(-1)
    dJ = -(sh.w * sh.rn * (apar * S - aper * sh.C)).sum(-1)
    rate = dE / sh.dE[:, None]
    dk = dJ / sh.Jc[:, None] - sh.kap * sh.dlnJ[:, None] * rate
    Gam = np.maximum(-rate, 1e-30)
    beta = np.clip(-dk / Gam, -1.0, 1.0)
    beta[:, -1] = np.maximum(beta[:, -1], 0.0) * 0.0
    return np.log(Gam), beta


def follow(sh, lnG, beta, l0, k0, times, floor=0.01, h=0.08):
    """Follow orbits (ln rc, kappa) to the given times. lnG, beta: (nm, nrc, nkap); returns (nt, nm, N)."""
    nm = lnG.shape[0]
    N = len(l0)
    l = np.tile(l0, (nm, 1))
    k = np.tile(k0, (nm, 1))
    im = np.repeat(np.arange(nm)[:, None], N, 1)
    lf = np.log(floor)
    outl, outk = [], []
    t = np.zeros_like(l)

    def look(l, k):
        i, j, a, b = sh.index(l, k)
        w00, w01, w10, w11 = (1 - a) * (1 - b), (1 - a) * b, a * (1 - b), a * b
        f = lambda T: w00 * T[im, i, j] + w01 * T[im, i, j + 1] + w10 * T[im, i + 1, j] + w11 * T[im, i + 1, j + 1]
        return np.exp(f(lnG)), f(beta)

    for T in times:
        for _ in range(3000):
            live = (t < T * (1 - 1e-12)) & (l > lf)
            if not live.any():
                break
            Ga, be = look(l, k)
            dt = np.where(live, np.minimum(h / Ga, T - t), 0.0)
            lm = l - 0.5 * dt * Ga
            km = np.clip(k - 0.5 * dt * Ga * be, sh.kap[0], sh.kap[-1])
            Gb, bb = look(lm, km)
            # step limited again when the rate rises quickly
            dt = np.minimum(dt, np.where(live, 2 * h / Gb, 0.0))
            l = l - dt * Gb
            k = np.clip(k - dt * Gb * bb, sh.kap[0], sh.kap[-1])
            t = t + dt
        else:
            raise RuntimeError("too many steps")
        l = np.maximum(l, lf)
        t = np.full_like(t, T)
        outl.append(l.copy())
        outk.append(k.copy())
    return np.array(outl), np.array(outk)


def project(sh, l, k, W):
    """Cumulative share seen inside X_EDGES and share with largest distance below 0.15, for each row of W."""
    i, j, a, b = sh.index(l, k)
    n1, n2 = len(sh.lrc), len(sh.kap)
    ii = np.concatenate([i * n2 + j, i * n2 + j + 1, (i + 1) * n2 + j, (i + 1) * n2 + j + 1])
    ww = np.concatenate([(1 - a) * (1 - b), (1 - a) * b, a * (1 - b), a * b])
    seen = sh.seen.reshape(n1 * n2, -1)
    apo = np.exp(sh.bilin(sh.lnra, l, k)) < 0.15
    cdf = np.empty((W.shape[0], seen.shape[1]))
    for s in range(W.shape[0]):
        g = np.bincount(ii, weights=ww * np.tile(W[s], 4), minlength=n1 * n2)
        cdf[s] = g @ seen
    return cdf, W @ apo


_shape_cache = {}


def shape_for(a0p, n):
    key = (round(float(np.log10(a0p)), 6), n)
    if key not in _shape_cache:
        sh = Shape(a0p, n)
        sh.start = sh.starts()
        _shape_cache[key] = sh
    return _shape_cache[key]


def forecast_galaxy(logM, logRe, logm, footing, n=0.8, stall="main", worlds=WORLDS, times=T_OUT):
    """Cumulative projected distributions: (world, start, mass, time, edge), and the share that reached the middle."""
    M, Re = 10.0 ** logM, 10.0 ** logRe
    a0p = A0[footing] * KMS2KPC * Re ** 2 / (G * M)
    sh = shape_for(a0p, n)
    tu = np.sqrt(Re ** 3 / (G * M)) * GYR
    l0, k0, W = sh.start
    nm = len(logm)
    out = np.empty((len(worlds), len(S_GRID), nm, len(times), len(X_EDGES)), np.float32)
    mid = np.empty((len(worlds), len(S_GRID), nm, len(times)), np.float32)
    for iw, wd in enumerate(worlds):
        R = [orbit_rates(sh, wd, 10.0 ** lm / M, RH / Re, stall) for lm in logm]
        lnG, beta = np.array([x[0] for x in R]), np.array([x[1] for x in R])
        L, K = follow(sh, lnG, beta, l0, k0, np.asarray(times) / tu)
        for im in range(nm):
            for it in range(len(times)):
                c, a = project(sh, L[it, im], K[it, im], W)
                out[iw, :, im, it], mid[iw, :, im, it] = c, a
    return out, mid

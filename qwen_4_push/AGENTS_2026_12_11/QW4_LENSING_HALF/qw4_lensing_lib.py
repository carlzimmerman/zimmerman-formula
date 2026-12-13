#!/usr/bin/env python3
"""QW4_LENSING_HALF shared machinery: constants, cosmology, profiles, exact projection, the
first-order lensing map of the record's chart, and the same-Lambda background.

Hypotheses H1-H9 as frozen in FROZEN_CRITERIA.md.  Record constants from SRH1R
(closure_2026_11_10/SRH1R_blind_lensing_regrade/srh1r_model.py, commit d74922437a):
G_SI = 6.674e-11, MSUN = 1.989e30, MPC = 3.0857e22, KPC = 3.0857e19, h = 0.6736,
Omega_b h^2 = 0.02237, Omega_c h^2 = 0.1200.  Nothing here is fitted.  No network.
"""
import math
import warnings
import numpy as np
from scipy.integrate import quad
warnings.filterwarnings('ignore')

G_SI = 6.674e-11
C_LIGHT = 299792458.0
MSUN = 1.989e30
KPC = 3.0857e19
MPC = 3.0857e22
H_HUBBLE = 0.6736
OMB_H2, OMC_H2 = 0.02237, 0.1200
OM = (OMB_H2 + OMC_H2) / H_HUBBLE ** 2
OL = 1.0 - OM

A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
FOOTINGS = ("canonical", "alt")
K_GRAV = 4.0 * math.pi * G_SI          # the record's K = 4 pi G

# ---------------------------------------------------------------- the record's Lambda, per footing
def Lambda_of(a0):
    """H8: rho_Lambda = Lambda/K, a0 = (1/2) c sqrt(G rho_Lambda)  =>  Lambda = 16 pi a0^2/c^2 [1/s^2]."""
    return 16.0 * math.pi * a0 ** 2 / C_LIGHT ** 2

def r_M(Mb, foot):
    return math.sqrt(G_SI * Mb * MSUN / A0[foot])

# ---------------------------------------------------------------- flat background (record constants)
def _E(z):
    return math.sqrt(OM * (1 + z) ** 3 + OL)

def chi(z, n=4000):
    """Comoving distance in metres, flat, Omega_L = 1 - Omega_m."""
    H0 = 100.0 * H_HUBBLE * 1e3 / MPC
    zz = np.linspace(0.0, z, n + 1)
    f = 1.0 / np.sqrt(OM * (1 + zz) ** 3 + OL)
    return (C_LIGHT / H0) * float(np.trapz(f, zz))

def geometry(zl=0.3, zs=1.0):
    Dl, Ds = chi(zl), chi(zs)
    Dls = Ds - Dl
    return dict(zl=zl, zs=zs, Dl=Dl, Ds=Ds, Dls=Dls, Deff=Dl * Dls / Ds, L=Ds)

# ---------------------------------------------------------------- profiles: rho(r) [kg/m^3]
def rho_point(Mb, r):
    return np.zeros_like(np.asarray(r, float))

def rho_lawhalo(Mb, foot, r, rt=None):
    """The record's law halo: M_cold(<r) = Mb (sqrt(1/4 + x^2) - 1/2), x = r/r_M (SRH1R's C_B).
    rho = (1/4 pi r^2) dM/dr.  Truncated at rt if given (a hard edge, mass conserved)."""
    r = np.asarray(r, float)
    rM = r_M(Mb, foot)
    x = r / rM
    dMdr = Mb * MSUN * x / (rM * np.sqrt(0.25 + x * x))
    out = dMdr / (4.0 * math.pi * r * r)
    if rt is not None:
        out = np.where(r <= rt, out, 0.0)
    return out

def M_lawhalo(Mb, foot, r, rt=None):
    r = np.asarray(r, float)
    rM = r_M(Mb, foot)
    x = np.minimum(r, rt) / rM if rt is not None else r / rM
    return Mb * MSUN * (np.sqrt(0.25 + x * x) - 0.5)

def rho_plummer(M, s, r):
    r = np.asarray(r, float)
    return 3.0 * M * MSUN / (4.0 * math.pi * s ** 3) * (1.0 + (r / s) ** 2) ** -2.5

# ---------------------------------------------------------------- exact projection, Sigma(R), M_2D(<R)
_GL = {}
def gl(n):
    if n not in _GL:
        _GL[n] = np.polynomial.legendre.leggauss(n)
    return _GL[n]

def sigma_proj(rho, R, umax, n=192):
    """Sigma(R) = 2 Int_0^umax rho(sqrt(R^2+z^2)) dz, z = R sinh t (R^2 + z^2 = R^2 cosh^2 t):
    the integrand is 2 rho R cosh t and decays like sech t for a 1/r^2 tail, so Gauss-Legendre in t
    converges geometrically.  R a scalar or array; umax the profile's outer edge."""
    R = np.atleast_1d(np.asarray(R, float))
    x, w = gl(n)
    out = np.zeros_like(R)
    for i, Ri in enumerate(R):
        t1 = math.asinh(umax / Ri)
        hw = 0.5 * t1
        t = hw * (x + 1.0)
        z = Ri * np.sinh(t)
        r = np.sqrt(Ri * Ri + z * z)
        out[i] = 2.0 * hw * float(np.sum(w * rho(r) * Ri * np.cosh(t)))
    return out

def _gl_panels(f, a, b, breaks=(), n=96):
    """Composite Gauss-Legendre on [a,b], split at the interior points in breaks."""
    pts = sorted([a] + [x for x in breaks if a < x < b] + [b])
    x, w = gl(n)
    tot = 0.0
    for lo, hi in zip(pts[:-1], pts[1:]):
        xs = lo + 0.5 * (hi - lo) * (x + 1.0)
        tot += 0.5 * (hi - lo) * float(np.sum(w * f(xs)))
    return tot

def M2d_sphere(rho, R, umax, breaks=(), n=None):
    """M_2D(<R) for a SPHERICAL density rho(u) [kg/m^3] of finite support (umax = outer edge).
       M_2D(<R) = M_3D(<R) + 4 pi Int_R^umax u^2 rho(u) [1 - sqrt(1 - R^2/u^2)] du,
    adaptive quadrature (scipy), profile kinks split at `breaks`, the sqrt endpoint removed by
    u = R (1 + y^2).  For R >= umax the answer is the total mass."""
    R = np.atleast_1d(np.asarray(R, float))
    out = np.zeros_like(R)
    for i, Ri in enumerate(R):
        rr = min(Ri, umax)
        pts = [b for b in breaks if 0.0 < b < rr]
        ins = quad(lambda u: 4.0 * math.pi * u * u * rho(u), 0.0, rr, points=pts or None, limit=400,
                   epsabs=0.0, epsrel=1e-13)[0]
        if Ri < umax:
            ymax = math.sqrt(max(0.0, umax / Ri - 1.0))
            ybr = [math.sqrt(b / Ri - 1.0) for b in breaks if Ri < b < umax]
            def fy(y):
                u = Ri * (1.0 + y * y)
                t = (Ri / u) ** 2                       # 1 - sqrt(1-t) = t/(1+sqrt(1-t)): no cancellation
                br = t / (1.0 + math.sqrt(max(0.0, 1.0 - t)))
                return 4.0 * math.pi * u * u * rho(u) * br * (2.0 * Ri * y)
            out[i] = ins + (quad(fy, 0.0, ymax, points=ybr or None, limit=400,
                                 epsabs=0.0, epsrel=1e-13)[0] if ymax > 0 else 0.0)
        else:
            out[i] = ins
    return out

def alpha_point(R, dist_ratio, Mb, zmax_factor=1e4, n=192):
    """Reduced deflection alpha_red(R) = (2/c^2)(D_ls/D_s) Int grad_perp psi dl for psi = -G M/r
    ->  4 G M (D_ls/D_s)/(c^2 R)  (dimensionless, radians).  dist_ratio = D_ls/D_s."""
    R = np.atleast_1d(np.asarray(R, float)); x, w = gl(n); out = np.zeros_like(R)
    GM = G_SI * Mb * MSUN
    for i, Ri in enumerate(R):
        zmax = zmax_factor * Ri
        t1 = math.asinh(zmax / Ri); hw = 0.5 * t1; t = hw * (x + 1.0); z = Ri * np.sinh(t)
        r = np.sqrt(Ri * Ri + z * z)
        out[i] = (2.0 * dist_ratio / C_LIGHT ** 2) * 2.0 * hw * float(np.sum(w * (GM * Ri / r ** 3) * Ri * np.cosh(t)))
    return out

def DeltaSigma(rho, R, umax, core_M=0.0, n=96, breaks=()):
    """DeltaSigma(R) = (core_M + M_2D,cold(<R))/(pi R^2) - Sigma_cold(R)   [SRH1R's definition].
    umax = outer edge of the declared profile; breaks = interior kinks of rho (e.g. a truncation)."""
    R = np.atleast_1d(np.asarray(R, float))
    Sig = sigma_proj(rho, R, umax, n=n)
    M2 = M2d_sphere(rho, R, umax, breaks=breaks)
    return (core_M + M2) / (math.pi * R ** 2) - Sig

# ---------------------------------------------------------------- the first-order lensing map (H6)
def lap_perp_point(GM):
    """lap_perp of psi = -GM/r (SI m^2/s^2), at transverse R and height z."""
    def f(R, z):
        r2 = R * R + z * z
        return (2.0 * GM / r2 ** 1.5 - 3.0 * GM * R * R / r2 ** 2.5) / C_LIGHT ** 2
    return f

def lap_perp_plummer(GM, s):
    """lap_perp of psi = -GM/sqrt(r^2+s^2) (SI)."""
    def f(R, z):
        r2 = R * R + z * z
        r = math.sqrt(r2)
        d1 = GM * r / (r2 + s * s) ** 1.5
        d2 = GM * ((r2 + s * s) ** -1.5 - 3.0 * r2 * (r2 + s * s) ** -2.5)
        return (d2 * (R * R / r2) + d1 * (2.0 / r - R * R / r ** 3)) / C_LIGHT ** 2
    return f

def lap_perp_quadratic(coef, Lam_nd):
    """lap_perp of coef * Lam_nd r^2 (dimensionless, Lam_nd in 1/m^2) = 4 coef Lam_nd."""
    return lambda R, z: 4.0 * coef * Lam_nd

def kappa_map(lap, R, zmax, Deff, n=192):
    """kappa(R) = Deff Int_{-zmax}^{zmax} lap dz with dimensionless psi (H6); Deff in metres.
    lap closures here return the dimensionless lap_perp (they divide the SI potential by c^2)."""
    R = np.atleast_1d(np.asarray(R, float))
    x, w = gl(n)
    out = np.zeros_like(R)
    for i, Ri in enumerate(R):
        t1 = math.asinh(zmax / Ri)
        hw = 0.5 * t1
        t = hw * (x + 1.0)
        z = Ri * np.sinh(t)
        vals = np.array([lap(Ri, zz) for zz in z])
        out[i] = Deff * 2.0 * hw * float(np.sum(w * vals * Ri * np.cosh(t)))
    return out

# qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

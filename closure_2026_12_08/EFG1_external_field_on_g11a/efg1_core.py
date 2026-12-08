"""EFG1 core (criteria EFG1_CRITERIA.md, committed alone first): QUMOND with a uniform external field around a point
mass, in units a0 = 1, r_M = sqrt(G M_b / a0) = 1, M_b = 1. The law nu(y) = 1/2 + sqrt(1/4 + 1/y).
Graded route (exact for an orientation-averaged stack, by Gauss): M_eff(<x) = x^2 (1/2) int nu(s) (y_i - e mu) dmu.
Light module: numpy and scipy only. Adopts nothing. kappa = 1/2 and 5.41 FITTED."""
import math
import numpy as np
from scipy.integrate import quad

def nu(y):
    y = np.asarray(y, float); return 0.5 + np.sqrt(0.25 + 1.0 / y)
def eN_of_g(g):
    """actual-field reading: nu(e) e = g  <=>  e = g^2 / (1 + g)  (a0 units)."""
    return g * g / (1.0 + g)
def Mph_iso(x):
    x = np.asarray(x, float); return np.sqrt(0.25 + x * x) - 0.5

# Gauss-Legendre in v, with 1 - mu = 2 v^2 (dmu = -4 v dv), v in [0, 1]: clusters nodes at mu -> 1 where s is smallest
_NV = 1200
_v, _w = np.polynomial.legendre.leggauss(_NV); _v = 0.5 * (_v + 1); _w = 0.5 * _w

def Meff(x, e):
    """M_eff(<x) / M_b, spherical average, external Newtonian field e (a0 units)."""
    x = np.atleast_1d(np.asarray(x, float)); yi = 1.0 / x ** 2
    if e == 0: return nu(yi)
    mu = 1 - 2 * _v ** 2; jac = 4 * _v * _w                      # int_{-1}^{1} f dmu = int_0^1 f(mu(v)) 4 v dv
    return x ** 2 * 0.5 * (_integrand(yi[:, None], e, mu[None, :]) * jac[None, :]).sum(1)

def _integrand(yi, e, mu):
    """nu(s) (y_i - e mu) with the uniform part e mu nu_e removed (it integrates to 0 exactly): stable when y_i << e.
    nu(s) - nu_e = (1/s - 1/e) / (sqrt(1/4 + 1/s) + sqrt(1/4 + 1/e)), 1/s - 1/e = (e - s) / (s e),
    e - s = (2 y_i e mu - y_i^2) / (e + s)."""
    s = np.sqrt(np.maximum(yi * yi + e * e - 2 * yi * e * mu, 1e-300))
    dnu = ((2 * yi * e * mu - yi * yi) / (e + s) / (s * e)) / (np.sqrt(0.25 + 1 / s) + np.sqrt(0.25 + 1 / e))
    return nu(s) * yi - e * mu * dnu

def Meff_quad(x, e):
    yi = 1.0 / x ** 2
    def f(mu):
        return float(_integrand(yi, e, mu))
    return x * x * 0.5 * quad(f, -1, 1, epsabs=0, epsrel=1e-13, limit=500, points=[1 - 1e-6])[0]

class PhantomTable:
    """R(x) = M_ph,E / M_ph,iso tabulated on a dense log grid (linear in log x); R = 1 below x = 1e-3."""
    def __init__(self, e, sign=+1, n=6000, xlo=1e-3, xhi=1e8):
        self.e = e; self.sign = sign
        self.lx = np.linspace(math.log(xlo), math.log(xhi), n); X = np.exp(self.lx)
        R = (Meff(X, e) - 1.0) / Mph_iso(X) if e > 0 else np.ones_like(X)
        self.R = R if sign > 0 else 2.0 - R                      # MUTATE: mirror the change (amplifying sign)
        self.xlo = xlo
    def Mph(self, x):
        x = np.asarray(x, float); lx = np.log(np.maximum(x, 1e-300))
        R = np.where(x < self.xlo, 1.0 if self.sign > 0 else 1.0, np.interp(lx, self.lx, self.R))
        return Mph_iso(x) * R

# ---------------- vector algebraic field (for K1b and the 2D check). Lens at origin, external Newtonian field e z^.
def galg(px, py, pz, e):
    r = np.sqrt(px * px + py * py + pz * pz); r3 = r ** 3
    gx, gy, gz = -px / r3, -py / r3, -pz / r3 + e
    s = np.sqrt(gx * gx + gy * gy + gz * gz); n = nu(s)
    return n * gx, n * gy, n * gz

def rho_fd(px, py, pz, e, hrel=1e-4):
    """QUMOND density (units M_b / r_M^3) = -div[nu g_N] / (4 pi), central differences, step hrel * r."""
    r = np.sqrt(px * px + py * py + pz * pz); h = hrel * r
    d = (galg(px + h, py, pz, e)[0] - galg(px - h, py, pz, e)[0]
         + galg(px, py + h, pz, e)[1] - galg(px, py - h, pz, e)[1]
         + galg(px, py, pz + h, e)[2] - galg(px, py, pz - h, e)[2]) / (2 * h)
    return -d / (4 * math.pi)

def check_2d(XR, e, n_mu=96, n_r=600, n_alpha=8, n_phi=96, n_l=1200, Lfac=60.0):
    """(a) volume integral of the FD density to XR (+ Gauss flux below 0.01 XR) vs Meff(XR);
       (b) Sigma at ring radius XR, averaged over sight-line orientations (GL in cos alpha) vs the 1D route's projection.
       Returns dict. Units: x, M_b."""
    out = {}
    # (a)
    rmin = 0.01 * XR; mu, wmu = np.polynomial.legendre.leggauss(n_mu)
    t, wt = np.polynomial.legendre.leggauss(n_r); lr = 0.5 * (t + 1) * math.log(XR / rmin) + math.log(rmin); r = np.exp(lr); wr = 0.5 * wt * math.log(XR / rmin) * r
    R_, M_ = np.meshgrid(r, mu, indexing="ij"); st = np.sqrt(1 - M_ ** 2)
    rho = rho_fd(R_ * st, 0 * R_, R_ * M_, e)
    vol = float((rho * 2 * math.pi * R_ ** 2 * wr[:, None] * wmu[None, :]).sum())
    Ma = float(Meff(rmin, e)[0]) + vol; Mb_ = float(Meff(XR, e)[0])
    out["a"] = dict(volume_plus_flux=Ma, gauss_1d=Mb_, rel=abs(Ma / Mb_ - 1))
    # (b) sight lines: l = L sinh(u) / sinh(1) spacing, symmetric
    L = Lfac * XR; u = np.linspace(-1, 1, n_l); l = L * np.sinh(4 * u) / math.sinh(4); dl = np.gradient(l)
    phi = (np.arange(n_phi) + 0.5) * 2 * math.pi / n_phi
    ca, wa = np.polynomial.legendre.leggauss(n_alpha); ca = 0.5 * (ca + 1); wa = 0.5 * wa   # cos alpha in [0, 1]
    sig = []
    for c in ca:
        sa = math.sqrt(1 - c * c); n_ = np.array([sa, 0.0, c]); u1 = np.array([c, 0.0, -sa]); u2 = np.array([0.0, 1.0, 0.0])
        P = (XR * (np.cos(phi)[:, None, None] * u1 + np.sin(phi)[:, None, None] * u2)) + l[None, :, None] * n_[None, None, :]
        rh = rho_fd(P[..., 0], P[..., 1], P[..., 2], e)
        sig.append(float((rh * dl[None, :]).sum(1).mean()))
    sig = np.array(sig); s2d = float((sig * wa).sum())
    # 1D route: rho_bar(r) = dMeff/dr / (4 pi r^2), projected on the same sight-line nodes
    rr = np.sqrt(XR ** 2 + l ** 2); hh = 1e-4 * rr
    rb = (Meff(rr + hh, e) - Meff(rr - hh, e)) / (2 * hh) / (4 * math.pi * rr ** 2)
    s1d = float((rb * dl).sum())
    out["b"] = dict(sigma_2d_orientation_avg=s2d, sigma_1d=s1d, rel=abs(s2d / s1d - 1),
                    sigma_parallel=float(sig[-1]), sigma_perpendicular=float(sig[0]), cos_alpha=ca.tolist(), sigma_by_alpha=sig.tolist())
    return out

def slab_1d_test(e, w=1.0, Sig=None, n=40001, L=60.0):
    """K1b: Gaussian slab, Newtonian field g_N,i(z) = -(Sig/2) erf(z / (sqrt 2 w)) (toward the plane), in an external
    Newtonian field e along its normal (Sig = e by default, so g_N keeps one sign and nu stays finite). 1D QUMOND solved
    by integrating dg/dz = div[nu(|g_N|) g_N] (finite differences) from the far side, started at the algebraic value;
    compared with the algebraic field. Returns max |diff| / max |field|."""
    Sig = e if Sig is None else Sig
    from scipy.special import erf
    z = np.linspace(-L, L, n); gNi = -0.5 * Sig * erf(z / (math.sqrt(2) * w)); gN = gNi + e
    F = nu(np.abs(gN)) * gN
    dz = z[1] - z[0]; src = np.gradient(F, dz, edge_order=2)            # = div of the algebraic field
    g = F[0] + np.concatenate([[0.0], np.cumsum(0.5 * (src[1:] + src[:-1]) * dz)])
    return float(np.max(np.abs(g - F)) / np.abs(F).max())

"""WFI7 common parts: catalogue, classes, the lone rule, the lensing of the law and of simulated halos. Reads no shear.
WFI7_STORE = folder for big files (outside git); WFI7_CAT = the DESI DR1 BGS group catalogue with star masses and red/blue labels repaired (WFI2 addendum A5, copy ML).
The lone rule is WFI2's (wfi2_lib.py); law() is the formula of GAP1's gap1_lib.py. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; "cold" means cold dark energy, never a particle."""
import os, sys, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
sys.dont_write_bytecode = True
import numpy as np
from scipy.spatial import cKDTree; TZ = getattr(np, "trapezoid", None) or np.trapz
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); EXT = os.path.join(REPO, "_external_data")
STORE = os.environ.get("WFI7_STORE", ""); C = 299792.458; GK = 4.30091e-6
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; A0K = {k: v * 3.0857e19 / 1e6 for k, v in A0.items()}; FT = ("canonical", "alt")
AREA, MEAS = 2720., .804
EB = (10.6, 10.9, 11.2, 11.7); ZC = ((.05, .20), (.05, .25), (.05, .30)); NC = 3; ISO, WV = .15, 1500.             # classes, their redshifts, the lone rule
ED = np.array([60., 75, 95, 120, 150, 190, 240, 300, 400, 550, 750, 1000]); NR = len(ED) - 1; IN = 7               # rings in kpc; the first IN lie within 300 kpc
_x = np.array([.5 - .5 / 3 ** .5, .5 + .5 / 3 ** .5]); RM = np.sqrt(ED[:-1, None] ** 2 + _x[None] * (ED[1:, None] ** 2 - ED[:-1, None] ** 2)).ravel()   # two radii per ring that give the area mean
def ring(y): return y.reshape(y.shape[:-1] + (NR, 2)).mean(-1)
_z = np.linspace(0, 1.5, 15001); _e = np.sqrt(.3 * (1 + _z) ** 3 + .7); _c = np.r_[0, np.cumsum(.5 * (1 / _e[1:] + 1 / _e[:-1]) * np.diff(_z))] * C / 70
def DC(z): return np.interp(z, _z, _c)                                                                              # Mpc, matter 0.3, H0 70
def uv(ra, de): r, d = np.radians(ra), np.radians(de); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
def cat():
    from astropy.io import fits
    D = fits.open(os.environ["WFI7_CAT"], memmap=True)[1].data; return {k: np.array(D[n]).astype(float) for k, n in dict(ra="RA", de="DEC", z="Z", lm="LOGMSTAR", q="QUIESCENT", fl="Z_ASSIGNED_FLAG", ap="APP_MAG_R", gr="G_R").items()}
def lone(c, h, iso=ISO, rad=1.):
    """WFI2's rule: no measured galaxy above the host's log star mass less iso within rad Mpc and 1500 km/s, no unmeasured target brighter than the host within 300 kpc"""
    ms = (c["fl"] == 0) | (c["fl"] == -1); dec = (c["de"] > c["de"][h].min() - 3) & (c["de"] < c["de"][h].max() + 3); sp = np.flatnonzero(ms & dec & (c["z"] > .03) & (c["z"] < .37)); un = np.flatnonzero(~ms & dec)
    T, TU = cKDTree(uv(c["ra"][sp], c["de"][sp])), cKDTree(uv(c["ra"][un], c["de"][un])); DA = DC(c["z"][h]) / (1 + c["z"][h]); u = uv(c["ra"][h], c["de"][h]); ok = np.ones(len(h), bool); z, lm, ap = c["z"], c["lm"], c["ap"]
    for a in range(0, len(h), 20000):
        s = slice(a, a + 20000)
        for t, (k, v, y) in enumerate(zip(h[s], T.query_ball_point(u[s], rad / DA[s], workers=3), TU.query_ball_point(u[s], .3 / DA[s], workers=3)), a):
            n = sp[np.array(v, int)]; n = n[(n != k) & (np.abs(C * (z[n] - z[k]) / (1 + z[k])) < WV)]; ok[t] = not np.any(lm[n] - lm[k] > -iso) and (not len(y) or ap[un[np.array(y, int)]].min() > ap[k])
    return ok
def klass(z, lm):
    k = np.full(len(z), -1)
    for i in range(NC): k[(lm >= EB[i]) & (lm < EB[i + 1]) & (z > ZC[i][0]) & (z < ZC[i][1])] = i
    return k
# ------------------------------------------------------------------ projected signals, Msun/pc^2
def law(M, foot, R=RM, rcut=1000., n=1200):
    """the law g^2/(a0+g) = g_N round a point mass M, its extra mass cut at rcut kpc: excess surface density at R"""
    a0 = A0K[foot]; mh = lambda r: M * (np.sqrt(1 + 4 * a0 * r ** 2 / (GK * M)) - 1) / 2; out = np.empty(len(R))
    for i, x in enumerate(R):
        u = np.linspace(0, np.arccosh(max(rcut / x, 1.)), n); r = x * np.cosh(u); rho = (mh(r * 1.0001) - mh(r * .9999)) / (2e-4 * r) / (4 * np.pi * r * r); S = 2 * TZ(rho * r, u); out[i] = (M + mh(x) + TZ(4 * np.pi * r * r * rho * (1 - np.tanh(u)) * x * np.sinh(u), u)) / (np.pi * x * x) - S
    return out / 1e6
LG = np.arange(10., 13.01, .05)
def lawtab(foot): return np.array([law(10 ** l, foot) for l in LG])
class Kernel:
    """a halo of virial mass 1 and scale radius 1, its centre a distance y off the axis: excess surface density at x, averaged round the ring. Profile: NFW times (t^2/(t^2+x^2))^2, t = tau c (Baltz et al. 2009; tau 2.6 fits simulated halos, Oguri and Hamana 2011), or NFW cut at c (tau None)"""
    CC = np.geomspace(2.5, 45, 12); X = np.geomspace(.02, 3000, 260); Y = np.geomspace(.02, 3000, 260)
    def __init__(s, tau=2.6):
        s.T = np.zeros((len(s.CC), len(s.Y) + 1, len(s.X)), "f4"); g = np.geomspace(1e-3, 9000, 900); e = np.r_[0, np.geomspace(1e-4, .06, 14), np.linspace(.06, np.pi, 49)[1:]]; ph = .5 * (e[1:] + e[:-1]); w = np.diff(e) / np.pi; xx = np.geomspace(1e-3, 3000, 800); dl = np.diff(np.log(xx))
        for i, c in enumerate(s.CC):
            t = None if tau is None else tau * c; rho = (lambda r: np.where(r < c, 1 / (r * (1 + r) ** 2), 0.)) if tau is None else (lambda r: (t * t / (t * t + r * r)) ** 2 / (r * (1 + r) ** 2)); r3 = np.geomspace(1e-5, c * .999999, 4000); m = TZ(4 * np.pi * r3 ** 3 * rho(r3), np.log(r3))
            u = np.linspace(0, 1, 700)[None] * np.arccosh(np.maximum((c if tau is None else 60 * t) / g, 1.))[:, None]; r = g[:, None] * np.cosh(u); S = 2 * TZ(rho(r) * r, u, axis=1) / m; lg = np.log(g)
            for j, y in enumerate(np.r_[0, s.Y]):
                q = np.sqrt(np.maximum((xx[:, None] - y) ** 2 + 4 * xx[:, None] * y * np.sin(ph / 2) ** 2, 1e-6)); Sb = (np.interp(np.log(q), lg, S) * w).sum(1); h = Sb * xx ** 2; M = np.r_[0, np.cumsum(.5 * (h[1:] + h[:-1]) * dl)] + Sb[0] * xx[0] ** 2 / 2; s.T[i, j] = np.interp(np.log(s.X), np.log(xx), 2 * M / xx ** 2 - Sb)
        s.c = np.exp(np.linspace(np.log(2.3), np.log(60), 300)); s.f = np.empty(300)                                  # highest circular speed over that at the virial radius, for this very profile: gives c from the catalogue's two speeds
        for i, c in enumerate(s.c): r = np.geomspace(1e-4, c * .999999, 3000); q = 1 / (r * (1 + r) ** 2) * (1. if tau is None else ((tau * c) ** 2 / ((tau * c) ** 2 + r * r)) ** 2); m = np.r_[0, np.cumsum(.5 * (q[1:] * r[1:] ** 3 + q[:-1] * r[:-1] ** 3) * np.diff(np.log(r)))]; s.f[i] = np.sqrt((m / r).max() / (m[-1] / r[-1]))
    def conc(s, M, Rv, Vm): return np.interp(np.clip(Vm / np.sqrt(GK * M / Rv), 1.0001, 2.5), s.f, s.c)
    def __call__(s, M, Rv, cc, y, R=RM):
        """M in Msun, Rv and offset y in kpc -> [halo, radius] in Msun/pc^2"""
        rs = Rv / cc; n = np.arange(len(M)); i = np.clip(np.interp(np.log(cc), np.log(s.CC), np.arange(len(s.CC))), 0, len(s.CC) - 1.001); i0 = i.astype(int); fi = (i - i0)[:, None]; dy = np.log(s.Y[1] / s.Y[0]); yy = np.log(np.maximum(y / rs, 1e-9) / s.Y[0]) / dy; j = np.clip(yy, 0, len(s.Y) - 1.001); j0 = j.astype(int); fj = (j - j0)[:, None]; j0 = np.where(yy < 0, -1, j0); fj = np.where(yy[:, None] < 0, 0., fj)
        dx = np.log(s.X[1] / s.X[0]); x = np.clip(np.log(R[None] / rs[:, None] / s.X[0]) / dx, 0, len(s.X) - 1.001); x0 = x.astype(int); fx = x - x0; o = 0; J, X0 = (j0 + 1)[:, None], x0
        for a, wa in ((0, 1 - fi), (1, fi)):
            I = (i0 + a)[:, None]; t = lambda b, d: s.T[I, b, X0 + d]; o = o + wa * ((1 - fj) * ((1 - fx) * t(J, 0) + fx * t(J, 1)) + fj * ((1 - fx) * t(J + 1, 0) + fx * t(J + 1, 1)))
        return o * (M / rs ** 2)[:, None] / 1e6

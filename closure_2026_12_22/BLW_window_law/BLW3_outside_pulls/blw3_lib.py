"""BLW3 library: the window law with sharp balls, exact for point masses. Information only; kappa = 1/2 and L* FITTED; footings never pooled.
Pull on a test body: a = Int dR R^2 Int dOmega n W_M(M(x+Rn,R),R), W_M = G M/(pi R^5) H(u), u = G M/(a0 R^2).
For point masses M is constant between the radii at which the growing ball (always touching x, centre in direction n) swallows a mass at offset v: R = v^2/(2 n.v), n.v > 0. With g(y) the law (units a0, y = g_N/a0):
  Int_R^inf R'^2 W_M dR' = a0/(2 pi) K(u_R),  K(v) = 2 (g + y g')(y = v/4);   Int_R^inf R'^2 W dR' = (a0 M/pi) g(G M/(4 a0 R^2)).
The second one gives the force on a body of finite mass exactly. BLW3_MUTATE=1 changes the deep constant 3/4 of H to 1/2."""
import os, sys, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np; np.seterr(all="ignore")
MUT = os.environ.get("BLW3_MUTATE") == "1"; FAC = 2 / 3 if MUT else 1.0
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; G = 6.6743e-11; MS = 1.98892e30; PC = 3.0856775814913673e16; KPC = 1e3 * PC; AU = 1.495978707e11
def H(u):
    u = np.maximum(u, 1e-30); q = np.sqrt(u + 16); s = np.sqrt(u); return 1 + FAC * (-.5 + q / (2 * s) - 4 / (s * q) - 16 / (s * q ** 3))
def law(y):  # the target law itself, never altered
    y = np.asarray(y, float); return .5 * (y + np.sqrt(y * y + 4 * y))
def g_(y): y = np.asarray(y, float); return y + FAC * (law(y) - y)
def K(v):
    y = np.maximum(np.asarray(v, float), 1e-300) / 4; r = np.sqrt(y * y + 4 * y); return 2 * (y * 2 + FAC * (.5 * (y + r) + .5 * y * (1 + (y + 2) / r) - 2 * y))
def C(u):                                                     # d(u H)/du = the answer of a ball to a little more mass
    e = 1e-4; return ((u * (1 + e)) * H(u * (1 + e)) - (u * (1 - e)) * H(u * (1 - e))) / (2 * e * u)
def sphere(nc=300, nf=300):
    c = (np.arange(nc) + .5) / nc * 2 - 1; f = (np.arange(nf) + .5) / nf * 2 * np.pi; c, f = np.meshgrid(c, f, indexing="ij"); s = np.sqrt(1 - c * c); return np.stack([s * np.cos(f), s * np.sin(f), c], -1).reshape(-1, 3), 4 * np.pi / (nc * nf)
def field(x, X, M, a0, n, dw, L=0.0, self_m=0.0):
    """pull at x (m/s^2) of points X [k,3] (m), M [k] (kg). self_m > 0: force per mass on a body of that mass sitting at x. L: balls below L are Newtonian (test bodies only)."""
    v = np.asarray(X, float) - np.asarray(x, float); d2 = (v ** 2).sum(1); p = n @ v.T; R = np.where(p > 1e-12 * np.sqrt(d2), d2 / np.maximum(2 * p, 1e-300), np.inf); o = np.argsort(R, 1); Rs = np.take_along_axis(R, o, 1); cum = np.cumsum(np.asarray(M, float)[o], 1); Rn = np.concatenate([Rs[:, 1:], np.full((len(n), 1), np.inf)], 1)
    if self_m:
        F = lambda M_, R_: M_ * g_(G * M_ / (4 * a0 * R_ ** 2)); q = lambda R_: F(cum + self_m, R_) - F(cum, R_) - F(self_m, R_); s = (a0 / np.pi) * (np.where(np.isfinite(Rs), q(np.where(np.isfinite(Rs), Rs, 1.)), 0) - np.where(np.isfinite(Rn), q(np.where(np.isfinite(Rn), Rn, 1.)), 0)).sum(1) / self_m
    else:
        def k(R_):
            fin = np.isfinite(R_); r = np.where(fin, R_, 1.); u = G * cum / (a0 * r * r); 
            if L: uL = G * cum / (a0 * L * L); u = np.where(r >= L, K(u), K(uL) + u - uL)
            else: u = K(u)
            return np.where(fin, u, 0)
        s = (a0 / (2 * np.pi)) * (k(Rs) - k(Rn)).sum(1)
    return dw * (n * s[:, None]).sum(0)
def Mpl(s, R):
    """share of a unit Plummer sphere (scale 1) inside a ball of radius R whose centre is s away; closed form"""
    s = np.maximum(s, 1e-4); a, b = s + R, s - R; A, B = np.sqrt(1 + a * a), np.sqrt(1 + b * b); m = .5 * (a / A - b / B + (1 / A - 1 / B) / s); sm = R < .02; return np.where(sm, R ** 3 * (1 + s * s) ** -2.5, np.clip(m, 0, 1))
_x, _w = np.polynomial.legendre.leggauss(200); LR = np.linspace(math.log(1e-3), math.log(3e4), 500)
def plummer_window(rs, y, host=None, rho=0.0, Lcuts=(0.0,)):
    """inward pull (units a0, scale a = 1, y = G m/(a0 a^2)) of a Plummer sphere in the window law, averaged over directions. host = (mass / own, distance / a): a point; rho: uniform medium, own masses per a^3. Only the system's own inner pull: the host's own field is left out (its trace is printed elsewhere).  Returns [r, Lcut]."""
    R = np.exp(LR)[:, None]; out = np.zeros((len(rs), len(Lcuts))); Mu = 4 / 3 * np.pi * rho * R ** 3; dl = LR[1] - LR[0]
    f = np.maximum(0, 1 - host[1] / (2 * R)) / 2 if host else 0 * R; Mh = host[0] if host else 0.0
    ex = lambda M: M * (H(y * M / R ** 2) - 1); base0, base1 = ex(Mu + 1e-300), ex(Mu + Mh)
    for i, r in enumerate(rs):
        s = np.sqrt(np.maximum(r * r + R * R + 2 * r * R * _x, 0)); m = Mpl(s, R); q = (1 - f) * (ex(m + Mu) - base0) + f * (ex(m + Mu + Mh) - base1); I = 2 * np.pi * (q * -_x * _w).sum(1) * y / np.pi / R[:, 0] ** 3 * R[:, 0]           # dR = R dlnR
        T = np.concatenate([np.cumsum((.5 * (I[1:] + I[:-1]) * dl)[::-1])[::-1], [0]]); gN = y * r / (1 + r * r) ** 1.5; out[i] = [gN + (T[0] if L <= math.exp(LR[0]) else np.interp(math.log(L), LR, T)) for L in Lcuts]
    return out

"""PRH1 blind second program, part 1: the shared machinery. Written from FROZEN_CRITERIA.md and AMENDMENT_A1.md alone.
One estimator for the sky and for the simulated universes:
  stack()  each host counted by its companions less chance ones; light, companions' profile and speeds kept by patch
  light()  NFW + the hosts' stars fitted to the light, concentration free by 0.15 dex round Dutton and Maccio (2014)
  jeans()  isotropic Jeans step with the companions' own number profile, projected and averaged over rings
  speeds() ring speeds = Jeans spread times sqrt(S), a lognormal mixture of Gaussians and a flat floor in every ring
Own choice, made before any sky number: only companions lighter than the host by more than 0.1 dex are used at ALL speeds,
because the host rule removes heavier ones inside 2,000 km/s only, and would leave a step in the floor.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"; os.environ["VECLIB_MAXIMUM_THREADS"] = "1"
import numpy as np
from scipy.optimize import least_squares, minimize
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.join(HERE, "..", "..", "..", "_external_data", "prh1")
G = 4.30091e-6                                                  # kpc (km/s)^2 / Msun
EB = np.array([10.6, 10.9, 11.2, 11.5, 11.8, 12.6]); SH = np.array([.05, .09, .15, .20, .26, .32]); LIM = np.array([9.5, 10., 10.3, 10.6, 10.8])
RC = np.array([280., 380., 560., 880., 1300.]); RED = 50 * 2 ** (np.arange(12) / 2.); RMID = np.sqrt(RED[1:] * RED[:-1]); GAP = .1
VB = np.arange(0, 4001, 50.); NV = len(VB) - 1; NS, NP_ = 5, 10    # speed bins; speed rings; profile rings
SUB = np.array([10.6, 10.7, 10.8, 10.9, 11., 11.1, 11.2, 11.3, 11.4, 11.5, 11.6, 11.7, 11.8, 11.9, 12.05, 12.6]); NCELL = (len(SUB) - 1) * 5
OPT = dict(rlo=70., rhi=1.42, sc=.15, rv=1., comp=True)
def cls(lm): return np.clip(np.digitize(lm, EB) - 1, 0, 4)                                   # hosts at 12.6 or above carry no pairs
def cell(lm, q): return np.clip(np.digitize(lm, SUB) - 1, 0, len(SUB) - 2) * 5 + q
def comp(R): return np.interp(np.log(R), np.log([34., 230., 800.]), [.76, .91, 1.])

# ---------------------------------------------------------------- stacking
class Stack:
    """sums kept by (patch, class, ...); tot(drop) gives them without one patch"""
    def __init__(s, npatch):
        s.n = npatch; s.L = np.zeros((npatch, 5, 7, 11)); s.V = np.zeros((npatch, 5, NS, NV)); s.V2 = np.zeros((npatch, 5, NS, NV)); s.N = np.zeros((npatch, 5, NP_)); s.E = np.zeros((npatch, 5, NP_)); s.H = np.zeros((npatch, 5, 4))
    def add(s, o):
        r = Stack(s.n + o.n)
        for k in ("L", "V", "V2", "N", "E", "H"): setattr(r, k, np.concatenate([getattr(s, k), getattr(o, k)]))
        return r
    def tot(s, drop=None):
        k = np.ones(s.n, bool)
        if drop is not None: k[drop] = False
        return {a: getattr(s, a)[k].sum(0) for a in ("L", "V", "V2", "N", "E", "H")}
def host_n(I, R, V, c, nh):
    """companions less chance ones inside RC, per host"""
    k = R < RC[c[I]]; return np.bincount(I[k & (np.abs(V) < 1500)], minlength=nh) - np.bincount(I[k & (np.abs(V) > 2500)], minlength=nh).astype(float)
def fill(S, p, c, I, R, V, w, usecomp, rv=1.):
    """speeds and number profile; p patch, c class of host, w weight of host"""
    a = np.abs(V); ci, pi, wi = c[I], p[I], w[I]; v = np.minimum((a / 50).astype(int), NV - 1)
    j = np.floor(np.log(R / 40) / np.log(rv * RC[ci] / 40) * NS).astype(int); k = (j >= 0) & (j < NS)
    x = np.ravel_multi_index((pi[k], ci[k], j[k], v[k]), S.V.shape); S.V += np.bincount(x, wi[k], S.V.size).reshape(S.V.shape); S.V2 += np.bincount(x, wi[k] ** 2, S.V.size).reshape(S.V.shape)
    j = np.floor(np.log(R / 40) / np.log(1.42 * RC[ci] / 40) * NP_).astype(int); sg = np.where(a < 1500, 1., np.where(a > 2500, -1., 0.)); k = (j >= 0) & (j < NP_) & (sg != 0); f = wi / (comp(R) if usecomp else 1.)
    x = np.ravel_multi_index((pi[k], ci[k], j[k]), S.N.shape); S.N += np.bincount(x, (f * sg)[k], S.N.size).reshape(S.N.shape); S.E += np.bincount(x, f[k] ** 2, S.N.size).reshape(S.N.shape)

def ring_mass_to_ds(O):
    """mass in the disc inside 50 kpc and in 44 fine rings -> mean Delta Sigma (Msun/pc^2) in the 11 rings"""
    e = np.geomspace(50, 50 * 2 ** 5.5, 45); A = np.pi * (e[1:] ** 2 - e[:-1] ** 2); sg = O[..., 1:] / A; Min = np.cumsum(O, -1)[..., :-1]
    ds = 2 * (Min - sg * np.pi * e[:-1] ** 2) * np.log(e[1:] / e[:-1]) / A                      # mean of M(<R)/(pi R^2) over a ring of even sg is this + sg; less sg
    return ((ds * A).reshape(ds.shape[:-1] + (11, 4)).sum(-1) / A.reshape(11, 4).sum(-1)) / 1e6

class Box:
    """one simulated universe: hosts, light per host, pairs; stack(T) mixes star mass and redshift shells as the sky does"""
    def __init__(s, nm, lostcut=0.):
        d = np.load(os.path.join(W, nm)); s.ax = []; rng = np.random.default_rng(5)
        for a in range(3):
            lm = d[f"lm{a}"]; I, R, V, lc = d[f"I{a}"], d[f"R{a}"].astype(float), d[f"V{a}"].astype(float), d[f"lc{a}"]; k = (lm[I] < EB[-1]) & (lc < lm[I] - GAP) & (R < 1.45 * RC[cls(lm)[I]])
            if lostcut: k &= ~((d[f"lost{a}"] > 0) & (rng.random(len(I)) < lostcut))
            s.ax.append((lm, d[f"pt{a}"] + 16 * a, ring_mass_to_ds(d[f"O{a}"].astype(float)), I[k], R[k], V[k], lc[k]))
    def stack(s, T, rv=1.):
        S = Stack(48); C = np.zeros(NCELL); tmp = []
        for lm, p, ds, I, R, V, lc in s.ax:
            c = cls(lm)
            for q in range(5): k = lc > LIM[q]; n = host_n(I[k], R[k], V[k], c, len(lm)); x = cell(lm, q); C += np.bincount(x, n, NCELL); tmp.append((k, n, x))
        f = np.where((C > 30) & (T > 0), T / np.maximum(C, 1), 0.); i = 0
        for lm, p, ds, I, R, V, lc in s.ax:
            c = cls(lm)
            for q in range(5):
                k, n, x = tmp[i]; i += 1; w = f[x]; fill(S, p, c, I[k], R[k], V[k], w, False, rv); g = p * 5 + c
                for r in range(11): S.L[:, :, 0, r] += np.bincount(g, n * w * ds[:, r], S.n * 5).reshape(S.n, 5)
                S.L[:, :, 1] += np.bincount(g, n * w, S.n * 5).reshape(S.n, 5)[:, :, None]
                for m, y in enumerate((n * w, n * w * 10 ** lm, n * w * .2, (n > 0) * w)): S.H[:, :, m] += np.bincount(g, y, S.n * 5).reshape(S.n, 5)
        return S

# ---------------------------------------------------------------- light
_x = np.geomspace(1e-4, 1e3, 4000)
def _nfw_ds(x):
    s = np.empty_like(x); a, b = x < 1, x > 1; y = x[a]; A = np.arccosh(1 / y) / np.sqrt(1 - y * y); s[a] = 2 * (A - 1) / (1 - y * y) ; y = x[b]; B = np.arccos(1 / y) / np.sqrt(y * y - 1); s[b] = 2 * (1 - B) / (y * y - 1); s[x == 1] = 2 / 3.
    g = np.empty_like(x); g[a] = A + np.log(x[a] / 2); g[b] = B + np.log(x[b] / 2); g[x == 1] = 1 + np.log(.5); return 4 * g / x ** 2 - s                      # in units of rho_s r_s
_t = _nfw_ds(_x); GX, GW = np.polynomial.legendre.leggauss(8)
def rhoc(z): return 2.775e11 * .49 * (.3 * (1 + z) ** 3 + .7) / 1e9                       # Msun / kpc^3, h = 0.7
def crel(M, z): return 10 ** (.520 + .385 * np.exp(-.617 * z ** 1.21) + (-.101 + .026 * z) * np.log10(M / 1e12 * .7))
mm = lambda x: np.log1p(x) - x / (1 + x)
def nfw_rings(M, c, z):
    r2 = (3 * M / (800 * np.pi * rhoc(z))) ** (1 / 3.); rs = r2 / c; ro = M / (4 * np.pi * rs ** 3 * mm(c)); lo, hi = RED[:-1, None], RED[1:, None]; R = .5 * (hi + lo) + .5 * (hi - lo) * GX
    return (np.interp(np.log(R / rs), np.log(_x), _t) * R * GW).sum(1) / (R * GW).sum(1) * ro * rs / 1e6, rs, ro
def star_rings(Ms): return 2 * Ms * np.log(RED[1:] / RED[:-1]) / (np.pi * (RED[1:] ** 2 - RED[:-1] ** 2)) / 1e6
def use(c, o): return (RED[:-1] > o["rlo"]) & (RMID < o["rhi"] * RC[c])
def light(ds, er, Ms, z, c, o):
    k = use(c, o); st = star_rings(Ms)
    f = lambda p: np.r_[((nfw_rings(np.exp(p[0]), np.exp(p[1]), z)[0] + st - ds) / er)[k], (p[1] - np.log(crel(np.exp(p[0]), z))) / np.log(10) / o["sc"]]
    m0 = np.log(np.array([5e11, 1e12, 3e12, 1e13, 5e13])[c]); s = least_squares(f, [m0, np.log(crel(np.exp(m0), z))], bounds=([20., 0.], [38., 4.]), x_scale=[1., .3]); return np.exp(s.x[0]), np.exp(s.x[1]), (f(s.x)[:-1] ** 2).sum(), k.sum()

# ---------------------------------------------------------------- the companions' profile and the Jeans step
TH = np.linspace(0, 5.3, 160); CH, SHH = np.cosh(TH), np.sinh(TH); DT = np.r_[.5, np.ones(158), .5] * (TH[1] - TH[0])
def nu(r, g, a): return (r / a) ** -g * (1 + r / a) ** (g - 3.)
def prof_rings(c, g, a):
    e = 40 * (1.42 * RC[c] / 40) ** (np.arange(NP_ + 1) / NP_); lo, hi = e[:-1, None], e[1:, None]; R = .5 * (hi + lo) + .5 * (hi - lo) * GX[1::2]; w = R * GW[1::2]; S = 2 * R * (nu(R[..., None] * CH, g, a) * CH * DT).sum(-1); return np.pi * 2 * (S * w).sum(1) * .5 * (e[1:] - e[:-1])
def profile(N, E, c):
    er = np.sqrt(np.maximum(E, E[E > 0].min()))
    def f(p):
        m = prof_rings(c, p[0], np.exp(p[1])); A = (m * N / er ** 2).sum() / (m * m / er ** 2).sum(); return np.r_[(A * m - N) / er, (p[0] - 1.) / .3, (p[1] - np.log(.4 * RC[c])) / 1.]
    s = least_squares(f, [1., np.log(.4 * RC[c])], bounds=([0., 2.], [2.2, 9.])); return s.x[0], np.exp(s.x[1]), (f(s.x)[:-2] ** 2).sum()
def jeans(M, c200, z, Ms, g, a, c, rv=1.):
    """rms speed along the line of sight in the NS rings"""
    _, rs, ro = nfw_rings(M, c200, z); e = 40 * (rv * RC[c] / 40) ** (np.arange(NS + 1) / NS); lo, hi = e[:-1, None], e[1:, None]; R = .5 * (hi + lo) + .5 * (hi - lo) * GX; w = R * GW; r = R[..., None] * CH; n = nu(r, g, a)
    Mr = 4 * np.pi * ro * rs ** 3 * mm(r / rs) + Ms; top = 2 * G * (R[..., None] ** 2 * SHH ** 2 * n * Mr / r ** 2 * DT).sum(-1); bot = 2 * R * (n * CH * DT).sum(-1); return np.sqrt((top * w).sum(1) / (bot * w).sum(1))

# ---------------------------------------------------------------- speeds
HX, HWt = np.polynomial.hermite_e.hermegauss(15); HWt = HWt / HWt.sum(); LSG = np.linspace(np.log(15), np.log(4000), 420)
from scipy.special import erf
_P = np.diff(erf(VB[None, :] / np.exp(LSG)[:, None] / np.sqrt(2)), axis=1); _P /= _P.sum(1, keepdims=True)
def mix(sj, lnS, tau, rms=True):
    mu = np.log(sj) + .5 * lnS - (tau ** 2 if rms else 0.); x = np.clip((mu[:, None] + tau * HX - LSG[0]) / (LSG[1] - LSG[0]), 0, len(LSG) - 1.001); i = x.astype(int); f = (x - i)[..., None]; return ((_P[i] * (1 - f) + _P[i + 1] * f) * HWt[:, None]).sum(1)
def floors(H, p):
    """best share of the floor in each ring: Newton steps on a one-dimensional concave likelihood"""
    f = np.full(len(H), .4); q = 1. / NV
    for _ in range(40):
        m = (1 - f)[:, None] * p + f[:, None] * q; d = (q - p) / m; g = (H * d).sum(1); h = (H * d * d).sum(1); fn = np.clip(f + g / np.maximum(h, 1e-30), 1e-5, 1 - 1e-5); done = np.abs(fn - f).max() < 1e-7; f = fn
        if done: break
    return f
def speeds(H, sj, tau0=.3, prior=None, rms=True):
    n = H.sum()
    def nll(p):
        t = abs(p[1]); m = mix(sj, p[0], t, rms); f = floors(H, m); L = -(H * np.log((1 - f)[:, None] * m + f[:, None] / NV)).sum()
        if prior: L += .5 * ((t - prior[0]) / prior[1]) ** 2 * prior[2]
        return L / n * 1e4
    s = minimize(nll, [.1, tau0], method="Nelder-Mead", options=dict(initial_simplex=[[.1, tau0], [.35, tau0], [.1, tau0 + .12]], xatol=2e-4, fatol=1e-4, maxiter=300)); t = abs(s.x[1]); m = mix(sj, s.x[0], t, rms); return s.x[0], t, floors(H, m), m

# ---------------------------------------------------------------- one class from sums
def dsigma(L):
    d = L[0] / L[1]
    if L[4].any(): d = d - L[3] / L[4]
    return d
def one(t, c, er, o, z=None, boost=1., noise=None, full=False, **kw):
    ds = dsigma(t["L"][c]) * boost
    if noise is not None: ds = ds + noise
    H = t["H"][c]; Ms = H[1] / H[0]; z = H[2] / H[0] if z is None else z; M, cc, x2, nk = light(ds, er, Ms, z, c, o); g, a, xp = profile(t["N"][c], t["E"][c], c); sj = jeans(M, cc, z, Ms, g, a, c, o["rv"]); lnS, tau, f, m = speeds(t["V"][c], sj, **kw)
    return dict(lnS=lnS, tau=tau, M=M, c=cc, x2=x2, nk=nk, g=g, a=a, xp=xp, sj=sj, f=f, ds=ds, Ms=Ms, z=z) if full else lnS

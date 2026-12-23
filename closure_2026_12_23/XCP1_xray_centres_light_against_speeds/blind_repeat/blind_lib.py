"""XCP1 blind repeat: own code, written from the frozen page alone (plus the input makers, for the file formats).
Information only; adopts nothing; kappa = 1/2, 5.41 and L* are FITTED; "cold" means cold dark energy, never a particle.
Units: R in R200X, speeds in V200X, light in Msun/pc^2 scaled to one reference cluster (S0ref)."""
import os
import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.special import erf

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "..", "..", "_external_data", "xcp1")
trapz = getattr(np, "trapezoid", None) or np.trapz
G = 4.30091e-9
rhocrit = lambda z: 2.775e11 * .49 * (.3 * (1 + z) ** 3 + .7)
R200 = lambda M, z: (3 * M / (800 * np.pi * rhocrit(z))) ** (1 / 3)              # Mpc
V200 = lambda M, z: np.sqrt(G * M / R200(M, z))                                  # km/s
SCALE = lambda M, z: M / (R200(M, z) * 1e6) ** 2                                 # Msun / pc^2
S0REF = SCALE(3e14, .17)
RING = np.geomspace(.1, 2., 11)
RMID = np.sqrt(RING[1:] * RING[:-1])
VR = np.geomspace(.1, 1., 6)                                                     # five rings for the speeds
NSUB = 4
SR = np.geomspace(.1, 1., 5 * NSUB + 1)                                          # finer rings inside them
SM = np.sqrt(SR[1:] * SR[:-1])
VMAX, NV = 4., 40
VE = np.linspace(0, VMAX, NV + 1)
SHELL = np.array([.05, .09, .15, .20, .26, .3201])
C0 = 4.

# ---------------------------------------------------------------- NFW
mu = lambda x: np.log1p(x) - x / (1 + x)


def _h(x):
    x = np.asarray(x, float)
    a = np.empty_like(x)
    lo, hi = x < 1 - 1e-6, x > 1 + 1e-6
    a[lo] = np.arccosh(1 / x[lo]) / np.sqrt(1 - x[lo] ** 2)
    a[hi] = np.arccos(1 / x[hi]) / np.sqrt(x[hi] ** 2 - 1)
    a[~lo & ~hi] = 1.
    return a


def nfw_sigma(x):
    d = x ** 2 - 1
    return np.where(np.abs(d) < 1e-5, 1 / 3., (1 - _h(x)) / np.where(np.abs(d) < 1e-5, 1, d))


nfw_cyl = lambda x: np.log(x / 2) + _h(x)                                        # projected mass inside x, NFW units

_e = np.array([np.sqrt(np.linspace(RING[k] ** 2, RING[k + 1] ** 2, 17)) for k in range(10)])
_sub = np.sqrt((_e[:, 1:] ** 2 + _e[:, :-1] ** 2) / 2)                           # equal-area radii in each ring


def light_model(m, c):
    """excess and surface density in the 10 rings, units M_X / R200X^2"""
    u = _sub / m ** (1 / 3)
    x = c * u
    s = c ** 2 / (2 * np.pi * mu(c)) * nfw_sigma(x)
    b = nfw_cyl(x) / (np.pi * u ** 2 * mu(c))
    f = m ** (1 / 3)
    return f * (b - s).mean(1), f * s.mean(1)


# ---------------------------------------------------------------- Jeans, isotropic
_lr = np.linspace(np.log(.02), np.log(30.), 500)
_r = np.exp(_lr)
_t = np.linspace(0, 6.5, 260)


def spread_los(m, c, cg, R=SM):
    """line-of-sight spread / V200X for mass m (times M_X), concentration c, tracers NFW of concentration cg"""
    nu = 1 / (_r * (1 + cg * _r) ** 2)
    M = m * mu(c * _r / m ** (1 / 3)) / mu(c)
    f = nu * M / _r                                                              # nu G M / r^2 dr = f dlnr
    d = .5 * (f[1:] + f[:-1]) * np.diff(_lr)
    P = np.r_[np.cumsum(d[::-1])[::-1], 0.]
    r = R[:, None] * np.cosh(_t)
    top = trapz(np.interp(r, _r, P, right=0.) * r, _t, axis=1)
    bot = trapz(np.interp(r, _r, nu, right=0.) * r, _t, axis=1)
    return np.sqrt(top / bot)


# ---------------------------------------------------------------- middle speed of each cluster
def middles(I, R, V, n, v2, reach):
    """fullest window of +- V200X (galaxies inside R200X), then the median of those within 2 V200X"""
    st = np.searchsorted(I, np.arange(n + 1))
    mid, num = np.full(n, np.nan), np.zeros(n, int)
    for i in range(n):
        v = V[st[i]:st[i + 1]]
        v = np.sort(v[R[st[i]:st[i + 1]] < 1])
        k = np.abs(v) < reach[i]
        if not k.any():
            continue
        t = v[k]
        cnt = np.searchsorted(v, t + v2[i], "right") - np.searchsorted(v, t - v2[i], "left")
        b = np.flatnonzero(cnt == cnt.max())
        c = t[b[np.argmin(np.abs(t[b]))]]
        c = np.median(v[np.abs(v - c) < 2 * v2[i]])
        mid[i], num[i] = c, (np.abs(v - c) < 2 * v2[i]).sum()
    return mid, num


# ---------------------------------------------------------------- the sky's light, per cluster
def load_light(z, M, allow_third_low=True, boost=False):
    """scaled excess y, weight w (1/variance), counts ratio b, reduced-shear factor a, cross and random signals"""
    n = len(z)
    out = {k: np.zeros((n, 10)) for k in ("y", "w", "b", "a", "x", "r", "rx")}
    s = SCALE(M, z)
    for nm in ("kids", "decade"):
        d = np.load(os.path.join(DATA, f"shear_{nm}.npz"))
        O, Or, ix = d["O"], d["Or"], d["idx"]
        good, low = ([3, 4], [2]) if nm == "kids" else ([3], [2])
        T = np.zeros((6, len(ix), 5, 10))
        Tr = np.zeros_like(T)
        for b in good + low:
            q = O[:, b, 2] > 0
            cb = np.mean(O[:, b, 1][q] ** 2 / O[:, b, 2][q])                      # cross scatter -> inverse variance units
            use = np.ones(len(ix), bool) if b in good else (z[ix] < .2) & allow_third_low
            f = np.ones((len(ix), 10))
            if boost:
                f = np.maximum(25 * O[:, b, 3].sum(0) / Or[:, b, 3].sum(0), 1.)[None] * f
            T[b] = O[:, b] / cb * use[:, None, None]
            T[b, :, 0] *= f
            Tr[b] = Or[:, b] / cb * use[:, None, None]
        T, Tr = T.sum(0), Tr.sum(0)
        W, Wr = np.maximum(T[:, 2], 1e-30), np.maximum(Tr[:, 2], 1e-30)
        sc = (S0REF / s[ix])[:, None]
        out["y"][ix] = (T[:, 0] / W - Tr[:, 0] / Wr) * sc
        out["x"][ix] = (T[:, 1] / W - Tr[:, 1] / Wr) * sc
        out["r"][ix] = Tr[:, 0] / Wr * sc
        out["rx"][ix] = Tr[:, 1] / Wr * sc
        out["w"][ix] = np.where(T[:, 2] > 0, 1 / (1 / W + 1 / Wr) / sc ** 2, 0)
        out["b"][ix] = np.where(T[:, 2] > 0, 25 * T[:, 2] / Wr, 0)
        out["a"][ix] = T[:, 4] / W * s[ix][:, None]
    return out


def light_noise(w, rings):
    T = light_model(1., C0)[0][rings] * S0REF
    return 1 / np.maximum((T ** 2 * w[:, rings]).sum(1), 1e-30)


# ---------------------------------------------------------------- stacks, kept by jackknife group
class Stack:
    """sums by group; every cluster counts with W on both sides (galaxies: W / n each)"""

    def __init__(s, W, grp, ng, y, w, b, a, I, R, v, n, extra=None):
        s.ng, s.N = ng, (W > 0).sum()
        B = W[:, None] * b
        add = lambda q: np.array([np.bincount(grp, q[:, k], ng) for k in range(10)]).T
        s.d, s.t = add(B), add(B * y)
        s.v = add(np.where(w > 0, B ** 2 / np.maximum(w, 1e-30), 0))
        s.a1, s.a2 = add(B * a), add(B * a * a)
        s.ex = None if extra is None else [add(B * e) for e in extra]
        g = W[I] / np.maximum(n[I], 1)
        k = (g > 0) & (np.abs(v) < VMAX)
        I, R, v, g = I[k], R[k], np.abs(v[k]), g[k]
        iv = np.minimum((v / VMAX * NV).astype(int), NV - 1)
        j = np.searchsorted(SR, R, "right") - 1
        q = (j >= 0) & (j < len(SM))
        nb = len(SM) * NV
        s.H = np.bincount(grp[I[q]] * nb + j[q] * NV + iv[q], g[q], ng * nb).reshape(ng, len(SM), NV)
        s.PE = np.geomspace(.1, 1.5, 13)
        j = np.searchsorted(s.PE, R, "right") - 1
        q = (j >= 0) & (j < 12)
        f = lambda sel, p: np.bincount(grp[I[sel]] * 12 + j[sel], g[sel] ** p, ng * 12).reshape(ng, 12)
        A, B_ = q & (v < 2), q & (v >= 3)
        s.pin, s.pout, s.pv = f(A, 1), f(B_, 1), f(A, 2) + 4 * f(B_, 2)

    def sums(s, drop=None):
        k = np.ones(s.ng, bool)
        if drop is not None:
            k[drop] = False
        o = {q: getattr(s, q)[k].sum(0) for q in ("d", "t", "v", "a1", "a2", "H", "pin", "pout", "pv")}
        if s.ex is not None:
            o["ex"] = [e[k].sum(0) / o["d"] for e in s.ex]
        return o


def fit_light(o, rings, sc=.15, reduced=False, nmul=1., var=None):
    Y = o["t"] / o["d"]
    var = o["v"] / o["d"] ** 2 * nmul if var is None else var
    a1, a2 = o["a1"] / o["d"], o["a2"] / o["d"]

    def model(p):
        F, S = light_model(np.exp(p[0]), C0 * 10 ** p[1])
        return S0REF * F * (1 + S * a1 + S * S * a2) if reduced else S0REF * F

    f = lambda p: (((Y - model(p)) ** 2 / var)[rings]).sum() + (p[1] / sc) ** 2
    r = minimize(f, [0., 0.], method="Nelder-Mead", options=dict(xatol=1e-5, fatol=1e-5, maxiter=800))
    chi = (((Y - model(r.x)) ** 2 / var)[rings]).sum()
    return np.exp(r.x[0]), C0 * 10 ** r.x[1], chi, Y, np.sqrt(var), model(r.x)


def fit_profile(o, PE):
    N, v = o["pin"] - 2 * o["pout"], np.maximum(o["pv"], 1e-30)

    def f(l):
        q = nfw_cyl(np.exp(l) * PE)
        t = np.diff(q)
        A = (N * t / v).sum() / (t * t / v).sum()
        return ((N - A * t) ** 2 / v).sum()

    return np.exp(minimize_scalar(f, bounds=(np.log(.3), np.log(20.)), method="bounded").x)


_gx, _gw = np.polynomial.hermite_e.hermegauss(9)
_gw = _gw / _gw.sum()


def fit_speed(H, sig, tau_fixed=None, start=None, floors=True):
    """spread asked for by the light times sqrt(S); lognormal mixture of root-mean-square 1; flat floor per ring"""
    ring = np.repeat(np.arange(5), NSUB)
    tot = H.sum()

    def nll(p):
        tau = tau_fixed if tau_fixed is not None else np.exp(p[1])
        x = np.exp(tau * _gx - tau ** 2)                                         # <x^2> = 1
        q = VE[None, :, None] / (sig[:, None, None] * np.exp(p[0] / 2) * x)
        cdf = (erf(q / np.sqrt(2)) * _gw).sum(2)
        K = np.diff(cdf, axis=1) / cdf[:, -1:]
        f = 1 / (1 + np.exp(-p[2:7]))
        P = (1 - f[ring])[:, None] * K + f[ring][:, None] / NV
        return -(H * np.log(P)).sum() / tot * 1e3

    p0 = np.r_[0., np.log(.25), np.full(5, -2.)] if start is None else start
    bd = [(-3, 3), (np.log(.02), np.log(.8))] + [(-7, 3)] * 5
    r = minimize(nll, p0, method="L-BFGS-B", bounds=bd, options=dict(maxiter=300, ftol=1e-10, gtol=1e-6))
    return r.x


def read(o, PE, rings, sc=.15, reduced=False, nmul=1., var=None, tau=None, start=None, vr=None):
    """one full reading: ln S, light mass, concentration, number profile, spread at .5 R200X"""
    m, c, chi, Y, eY, mod = fit_light(o, rings, sc, reduced, nmul, var)
    cg = fit_profile(o, PE)
    sig = spread_los(m, c, cg)
    H = o["H"]
    if vr is not None:
        H = H * (SM < vr)[:, None]
    p = fit_speed(H, sig, tau, start)
    s5 = spread_los(m, c, cg, np.array([.5]))[0] * np.exp(p[0] / 2)
    return dict(lnS=p[0], m=m, c=c, cg=cg, chi=chi, s5=s5, tau=np.exp(p[1]), p=p, Y=Y, eY=eY, mod=mod,
                f=1 / (1 + np.exp(-p[2:])))


def jack(S, rings, keys=("lnS", "m", "s5"), **kw):
    full = read(S.sums(), S.PE, rings, **kw)
    kw = dict(kw, start=full["p"])
    r = np.array([[q[k] for k in keys] for q in (read(S.sums(g), S.PE, rings, **kw) for g in range(S.ng))])
    e = np.sqrt((S.ng - 1) / S.ng * ((r - r.mean(0)) ** 2).sum(0))
    return full, dict(zip(keys, e)), r[:, 0]

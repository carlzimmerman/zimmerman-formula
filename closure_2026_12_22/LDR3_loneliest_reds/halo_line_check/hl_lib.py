"""LDR3 halo-line check: shared parts. The line fit, the pairs and the law tables are LDR3's own (imported, not changed). Halo masses here are Bryan-Norman virial masses in solar masses at z = 0.187 unless said. No real companion speed is read. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys, json; HC = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HC))
from ldr3_line import *; from ldr3_sim import simname; from rbs1_lib import KPC, G as GN, MS; from rbs1_shape import RR as LR3
CA = os.path.join(HC, "cache"); LB = np.arange(10.3, 11.81, .1); LBM = .5 * (LB[1:] + LB[:-1]); ZS, OMS, HS = .1865, .307, .678; E6 = np.array([10.3, 10.6, 10.9, 11.1, 11.3, 11.5, 11.8])

def simx(nm, no=0.):
    """LDR3's simulated sample, with halo mass, central flag, loneliness share and 'locally biggest' flag of each host"""
    S = simlone(nm, no); u = np.load(os.path.join(CA, f"um_{no:g}.npz")); n = len(u["lm"])
    assert len(S["lm"]) == 3 * n and np.allclose(S["lm"][:n], u["lm"])
    S["lone"] = np.concatenate([np.load(simname(nm, x, no))["lone"] for x in range(3)])
    for k in ("cen", "lbg", "mp", "v", "vmp", "r", "lmt"): S[k] = np.tile(u[k], 3)
    S["mv"] = S["mv"].astype(float); S["host"] = np.tile(np.arange(n), 3); return S

_H = {}
def held(nm, S, foot):
    """held baryons of simulated hosts, LDR3's rule"""
    R = _H.setdefault(nm, real(nm)); return simheld(R, S, foot)

_N = [0]
def fitline(S, nm, foot="canonical", nb=0, seed=5):
    """a, b (first row) and redraws"""
    _N[0] += 1; return line3(S, held(nm, S, foot), foot, nm, nb=nb, key=f"call{_N[0]}", seed=seed)          # a new law table each time: the companion profile changes with the weights

def binof(lm): return np.clip(((lm - LB[0]) / .1 + 1e-9).astype(int), 0, len(LBM) - 1)

def wq(x, w, q=(.16, .5, .84)):
    o = np.argsort(x); c = np.cumsum(w[o]); return np.interp(np.array(q) * c[-1], c - .5 * w[o], x[o])

def rel(lm, mv, w, e):
    """median, half spread, log of the mean mass, mean of the log, mean log star mass, weight, per bin"""
    o = []
    for a, b in zip(e[:-1], e[1:]):
        k = (lm >= a) & (lm < b) & (w > 0)
        if k.sum() < 5: o.append([np.nan] * 6); continue
        q = wq(mv[k], w[k]); o.append([q[1], (q[2] - q[0]) / 2, np.log10(np.average(10 ** mv[k], weights=w[k])), np.average(mv[k], weights=w[k]), np.average(lm[k], weights=w[k]), w[k].sum()])
    return np.array(o)

def slope(lm, mv, w, lo=10.6, hi=11.6):
    """straight line of log halo mass on log star mass"""
    k = (lm >= lo) & (lm < hi) & (w > 0); return float(np.polyfit(lm[k], mv[k], 1, w=np.sqrt(w[k]))[0])

# ---- halo mass definitions
def mu(x): return np.log(1 + x) - x / (1 + x)
def rhoc(z, Om=OMS, h=HS): return 3 * (100 * h / 3.0857e19) ** 2 * (Om * (1 + z) ** 3 + 1 - Om) / (8 * np.pi * GN)      # kg / m^3
def omz(z, Om=OMS): return Om * (1 + z) ** 3 / (Om * (1 + z) ** 3 + 1 - Om)
def over(kind, z, Om=OMS):
    """overdensity over critical: '200c', '200m', '100c', 'vir'"""
    if kind == "vir": x = omz(z, Om) - 1; return 18 * np.pi ** 2 + 82 * x - 39 * x * x
    return float(kind[:-1]) * (1. if kind[-1] == "c" else omz(z, Om))
def cvir(lM, z=ZS): return 10 ** (1.025 - .097 * (lM - 12 + np.log10(HS))) * (1 + z) ** -.4          # Dutton & Maccio 2014 virial fit at z = 0, with a mild fall with z
def tovir(lM, kind, z=.1):
    """log mass of a given definition -> virial at the same z, by the NFW profile"""
    lM = np.atleast_1d(np.asarray(lM, float)); v = lM.copy()
    if kind == "vir": return v
    r = over(kind, z) / over("vir", z)
    for _ in range(12):
        c = cvir(v, z); lo, hi = np.full_like(c, .05), np.full_like(c, 80.)
        for _ in range(50): m = .5 * (lo + hi); t = mu(m) / m ** 3 > r * mu(c) / c ** 3; lo, hi = np.where(t, m, lo), np.where(t, hi, m)
        v = lM - np.log10(mu(.5 * (lo + hi)) / mu(c))
    return v
def acc_nfw(lM, c, z=ZS):
    """acceleration on LDR's radius grid for a virial NFW halo, m/s^2"""
    M = 10 ** lM * MS; rv = (3 * M / (4 * np.pi * over("vir", z) * rhoc(z))) ** (1 / 3) / KPC; x = LR3 / rv * c; return GN * M * mu(x) / mu(c) / (LR3 * KPC) ** 2

# ---- turning simulated hosts to another halo mass at fixed star mass
def tilt(lm, mv, w, target, kind="mean", sd=None):
    """per 0.1 dex of star mass the factor exp(A x + B x^2) that brings the weighted parent sample (lm, mv, w) to a target mean of the log ('log') or log of the mean mass ('mean') and, if sd is given, to that spread. target: value per bin of LBM. Returns the log of the factor as a function of (lm, mv)"""
    from scipy.optimize import root
    P = np.zeros((len(LBM), 3)); got = np.full((len(LBM), 2), np.nan); k0 = binof(lm)
    for b in range(len(LBM)):
        k = (k0 == b) & (w > 0)
        if k.sum() < 8 or not np.isfinite(target[b]): P[b] = P[b - 1]; continue
        x, u = mv[k], w[k]; x0 = np.average(x, weights=u)
        def st(q):
            e = q[0] * (x - x0) + q[1] * (x - x0) ** 2; f = u * np.exp(e - e.max()); m = np.average(x, weights=f)
            return (m if kind == "log" else np.log10(np.average(10 ** (x - x0), weights=f)) + x0), np.sqrt(np.average((x - m) ** 2, weights=f))
        if sd is None:
            lo, hi = -60., 60.
            for _ in range(60):
                m = .5 * (lo + hi)
                if st((m, 0.))[0] < target[b]: lo = m
                else: hi = m
            q = (m, 0.)
        else: q = root(lambda q: [st(q)[0] - target[b], st(q)[1] - sd[b]], [0., 0.]).x
        P[b] = q[0], q[1], x0; got[b] = st(q)
    def f0(lm_, mv_): b = binof(lm_); return P[b, 0] * (mv_ - P[b, 2]) + P[b, 1] * (mv_ - P[b, 2]) ** 2
    Z = np.zeros(len(LBM)); t = f0(lm, mv)
    for b in range(len(LBM)):          # the number of galaxies at each star mass stays
        k = (k0 == b) & (w > 0); Z[b] = np.log(np.average(np.exp(t[k]), weights=w[k])) if k.sum() >= 8 else Z[b - 1]
    def f(lm_, mv_): return f0(lm_, mv_) - Z[binof(lm_)]
    f.P, f.got = P, got; return f

def turned(S, f, cap=30.):
    """hosts weighted by the factor at their noise-free star mass; every 0.1 dex of measured star mass keeps its share of counted hosts. lone2: the lonely hosts, weighted"""
    X = dict(S); u = np.exp(np.minimum(f(S["lmt"], S["mv"]), np.log(cap))); b = binof(S["lm"]); a, c = np.bincount(b, S["hw"], len(LBM)), np.bincount(b, S["hw"] * u, len(LBM)); X["hw"] = S["hw"] * u * np.divide(a, c, out=np.zeros_like(a), where=c > 0)[b]; X["lone2"] = S["lone"] * u; return X

def neff(S, e=E6):
    o = []
    for a, b in zip(e[:-1], e[1:]): h = S["hw"][(S["lm"] >= a) & (S["lm"] < b)]; o.append(float(h.sum() ** 2 / max((h * h).sum(), 1e-30)))
    return o

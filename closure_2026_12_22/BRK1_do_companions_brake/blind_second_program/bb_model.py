"""BRK1 blind: falling-in companions and what braking does to their numbers. Own orbit code (bb_orbit.c) through ctypes.
Published inputs: merger rate and mean growth (Fakhouri et al. 2010), arrival orbits at r200 (Jiang et al. 2015, table 2), concentrations (Dutton & Maccio 2014)."""
import ctypes, hashlib, os, subprocess, sys, time
from bb_common import *
from scipy.interpolate import interp1d
G = 4.30091e-6; OM, H0 = .307, 67.8; ZE = 1 / .842842 - 1; TU = .9778                    # TU: Gyr per kpc/(km/s)
def lib():
    src = os.path.join(HERE, "bb_orbit.c"); tag = hashlib.md5(open(src, "rb").read()).hexdigest()[:10]; so = os.path.join(BIG, f"bb_orbit_{tag}.so")
    if not os.path.exists(so): subprocess.check_call(["cc", "-O3", "-ffast-math", "-mcpu=native", "-shared", "-fPIC", "-o", so + ".part", src, "-lm"]); os.replace(so + ".part", so)
    return ctypes.CDLL(so)
E = lambda z: np.sqrt(OM * (1 + z) ** 3 + 1 - OM); mu = lambda c: np.log1p(c) - c / (1 + c)
rhoc = lambda z: 3 * (H0 / 1e3 * E(z)) ** 2 / (8 * np.pi * G)                            # Msun / kpc^3
def dvir(z): x = OM * (1 + z) ** 3 / E(z) ** 2 - 1; return 18 * np.pi ** 2 + 82 * x - 39 * x * x       # Bryan & Norman, over critical
def cvir(M, z): return 10 ** (.537 + (1.025 - .537) * np.exp(-.718 * z ** 1.08) + (-.097 + .024 * z) * np.log10(M * .678 / 1e12))
def rvir(M, z): return (3 * M / (4 * np.pi * dvir(z) * rhoc(z))) ** (1 / 3)
_z = np.linspace(ZE, 7, 4001); _t = np.r_[0, np.cumsum(.5 * (1 / ((1 + _z) * E(_z)))[1:] * np.diff(_z) + .5 * (1 / ((1 + _z) * E(_z)))[:-1] * np.diff(_z))] * 977.8 / H0      # Gyr before the end
def grow(M0):
    """mean growth backwards from M0 at the end; mass at each _z"""
    M = np.zeros(len(_z)); M[0] = M0
    f = lambda M, z: 46.1 * (M / 1e12) ** 1.1 * (1 + 1.11 * z) * E(z) * 1e9
    for i in range(len(_z) - 1): dt = _t[i + 1] - _t[i]; k = f(M[i], _z[i]); M[i + 1] = M[i] - dt * f(max(M[i] - .5 * dt * k, 1e6), .5 * (_z[i] + _z[i + 1]))
    return M
def mstar(M): x = M / 10 ** 11.9; return .055 * M / (x ** -1.1 + x ** .62)              # mean star mass of centrals; checked against UniverseMachine in bb_known1.py
JM = np.array([12., 13., 14.])   # rows: mass-ratio class; columns host mass
JB = np.array([[.049, .548, 1.229], [1.044, 1.535, 3.396], [2.878, 3.946, 2.982]]); JU = np.array([[1.220, 1.231, 1.254], [1.181, 1.201, 1.236], [1.100, 1.100, 1.084]])
JS = np.array([[.077, .094, .072], [.073, .083, .118], [.091, .139, .187]]); JG = np.array([[.109, .114, .110], [.098, .087, .050], [.071, .030, .0]])


def arrive(lgM, M0, n, seed=0, zmax=5.):
    """n arrivals onto a host that ends with M0: time, mass, orbit at the virial radius, and each one's weight (true number per host)"""
    g = np.random.default_rng([31, seed, int(round(lgM * 100))]); u = (np.arange(n) + g.random(n)) / n; tm = np.interp(zmax, _z, _t); t = tm * g.permutation(u); z = np.interp(t, _t, _z)
    Mh = np.interp(z, _z, grow(M0)); lm = MUE[0] + (MUE[-1] + .15 - MUE[0]) * g.random(n); m = M0 * 10 ** lm; xi = m / Mh
    rate = .0104 * (Mh / 1e12) ** .133 * xi ** -1.995 * np.exp((xi / .00972) ** .263) * (1 + z) ** .0993; dzdt = (1 + z) * E(z) * H0 / 977.8
    w = np.where(xi <= 1, rate * xi * np.log(10) * (MUE[-1] + .15 - MUE[0]) * dzdt * tm / n, 0.)
    cl = np.where(xi < .005, 0, np.where(xi < .05, 1, 2)); lh = np.clip(np.log10(Mh), 12, 14); q = lambda T: np.array([np.interp(lh, JM, T[k]) for k in range(3)])[cl, np.arange(n)]
    B, U, s, gm = q(JB), q(JU), q(JS), q(JG); v = np.full(n, 9.)
    for _ in range(60):
        k = np.abs(v - U) > .55
        if k.any(): v[k] = U[k] + s[k] * g.standard_normal(k.sum()) + gm[k] * np.tan(np.pi * (g.random(k.sum()) - .5))
    v = np.where(np.abs(v - U) > .55, U, v); p = g.random(n); lo, hi = np.zeros(n), np.ones(n)
    for _ in range(40): x = (lo + hi) / 2; F = ((np.expm1(B * x)) / B - x) / (np.expm1(B) / B - 1); lo, hi = np.where(F < p, x, lo), np.where(F < p, hi, x)
    c = np.clip(cvir(Mh, z), 2.5, 30); Rv = rvir(Mh, z); rs = Rv / c; m0 = Mh / mu(c); y = np.linspace(0, 1, 60); R2 = Rv.copy(); d = 200 * rhoc(z) * 4 * np.pi / 3
    for _ in range(60): R2 = (m0 * mu(R2 / rs) / d) ** (1 / 3)
    V2 = np.sqrt(G * m0 * mu(R2 / rs) / R2); vr, vt = v * x * V2, v * np.sqrt(1 - x ** 2) * V2; phi = lambda r: -G * m0 * np.log1p(r / rs) / r         # move out to the virial radius with energy and spin kept
    Lz = vt * R2; e2 = v * v * V2 * V2 + 2 * (phi(R2) - phi(Rv)); ro = Rv.copy(); vtt = Lz / ro; vr2 = e2 - vtt ** 2; k = vr2 <= 0; ro[k] = R2[k]; vtt[k] = vt[k]; vr2[k] = vr[k] ** 2
    return dict(t=t, z=z, m=m, xi=xi, w=w, lmu=lm, r=ro, vr=-np.sqrt(vr2), vt=vtt, cs=np.clip(cvir(m, z), 2.5, 40), rv=rvir(m, z))


def track(M0, n=400, tmax=13.):
    t = np.linspace(-tmax, .01, n); z = np.interp(-t, _t, _z); M = np.interp(z, _z, grow(M0)); c = np.clip(cvir(M, z), 2.5, 30); R = rvir(M, z); ms = mstar(M0) * M / M0; a = 5. * (mstar(M0) / 5e10) ** .7 / 1.815 * (M / M0) ** .7
    return t / TU, M, R / c, M / mu(c), ms, a


def run(A, M0, K, S, alpha=.6, lost=.02, rmerge=8., eta=.05):
    lb = lib(); n = len(A["t"]); D = ctypes.c_double; P = np.ctypeslib.ndpointer(float, flags="C"); lb.orbits.argtypes = [ctypes.c_int] + [P] * 7 + [ctypes.c_int, D, D] + [P] * 5 + [D] * 7 + [P] * 3 + [ctypes.POINTER(ctypes.c_long)]
    T, M, rs, m0, ms, a = track(M0); rf, mf, rp = np.zeros((3, n)); ns = ctypes.c_long(); f = lambda x: np.ascontiguousarray(x, float)
    lb.orbits(n, f(-A["t"] / TU), f(A["r"]), f(A["vr"]), f(A["vt"]), f(A["m"]), f(A["cs"]), f(A["rv"]), len(T), T[0], T[1] - T[0], f(M), f(rs), f(m0), f(ms), f(a), 0., K, S, alpha, lost, rmerge, eta, rf, mf, rp, ctypes.byref(ns))
    return rf, mf, rp, ns.value


def hist(A, rf, M0):
    """mean number per host in (mass ratio, distance / virial radius) and the Monte Carlo error"""
    x = rf / rvir(M0, ZE); k = rf > 0; h = np.histogram2d(A["lmu"][k], x[k], [MUE, XE], weights=A["w"][k])[0]; e = np.histogram2d(A["lmu"][k], x[k], [MUE, XE], weights=A["w"][k] ** 2)[0]
    return h, np.sqrt(e)

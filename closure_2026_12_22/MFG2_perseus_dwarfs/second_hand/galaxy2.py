#!/usr/bin/env python3
"""MFG2 second hand: a galaxy, its four worlds, and orbits with friction (orbit2.c). Own code: Prugniel-Simien stars, Jeans speeds, local Chandrasekhar friction.
Units kpc, km/s, Msun; time kpc/(km/s) = 0.9778 Gyr. kappa = 1/2 FITTED. Information only, adopts nothing."""
import ctypes as c, os, subprocess
import numpy as np
from scipy.special import gammainc, gamma, erf
H = os.path.dirname(os.path.abspath(__file__)); G = 4.30091e-6; A0 = {"canonical": 9.3603e-11 * 3.0856776e13, "alt": 1.1312e-10 * 3.0856776e13}; GY = 0.9777922
R = np.geomspace(1e-3, 600, 1600); LQ = np.log(R)
nu = lambda y, a0: 0.5 + np.sqrt(0.25 + a0 / np.maximum(y, 1e-14))
def ctz(y, x): return np.concatenate([[0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(x))])
def ps(n): return 1 - 0.6097 / n + 0.05463 / n ** 2, 2 * n - 1 / 3 + 0.009876 / n
def stars(Re, n):
    """density (total 1) and mass inside R of a Sersic galaxy, Prugniel & Simien's form"""
    n = max(n, 0.6); p, b = ps(n); x = R / Re; a = n * (3 - p); m = gammainc(a, b * x ** (1 / n)); d = x ** (-p) * np.exp(-b * x ** (1 / n)); return d / (4 * np.pi * Re ** 3 * n * b ** (-a) * gamma(a)), m
def jeans(d, g): q = d * g; I = ctz((q * R)[::-1], -LQ[::-1])[::-1]; return np.sqrt(np.maximum(I, 0) / np.maximum(d, 1e-290))
def outside(Rcl, a0=None, M=6.65e14, r200=1790.0, cc=5.0):
    """Newton pull of Perseus at 1.2 times the distance on the sky"""
    d = 1.2 * Rcl; f = lambda x: np.log(1 + x) - x / (1 + x); return G * M * f(cc * d / r200) / f(cc) / d ** 2
class P(c.Structure): _fields_ = [("q0", c.c_double), ("dq", c.c_double), ("nq", c.c_int), ("law", c.c_int), ("ncomp", c.c_int)] + [(k, c.c_double) for k in ("a0", "C", "beta", "gam", "soft", "eta", "rfloor")] + [(k, c.POINTER(c.c_double)) for k in ("g", "gn", "lr1", "s1", "lr2", "s2", "lm")]
_lib = None
def lib():
    global _lib
    if _lib is None:
        so, src = os.path.join(H, "cache", "orbit2.so"), os.path.join(H, "orbit2.c")
        if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src): subprocess.run(["clang", "-O3", "-ffast-math", "-shared", "-o", so, src], check=True)
        _lib = c.CDLL(so)
    return _lib
D = c.POINTER(c.c_double); ptr = lambda a: a.ctypes.data_as(D)
class Galaxy:
    def __init__(s, world, foot, M, Re, n, Rcl=None, halocut=None):
        s.w, s.a0, s.Re, s.M = world, A0[foot], Re, M; rho, m = stars(Re, n); s.rho, s.m = M * rho, M * m; s.gN = G * s.m / R ** 2; ge = outside(Rcl) if world == "E" else 0.0; s.gt = np.sqrt(s.gN ** 2 + ge ** 2); s.g = nu(s.gt, s.a0) * s.gN
        s.s1 = np.maximum(jeans(s.rho, s.g), 0.5); mh = (s.g - s.gN) * R ** 2 / G; s.rhoh = np.maximum(np.gradient(mh, R) / (4 * np.pi * R ** 2), 1e-30)
        if halocut: s.rhoh = s.rhoh / (1 + (R / halocut) ** 6)
        s.s2 = np.maximum(jeans(s.rhoh, s.g), 0.5); s.t = [np.ascontiguousarray(a, dtype=float) for a in (s.g, s.gt, np.log(np.maximum(s.rho, 1e-30)), s.s1, np.log(s.rhoh), s.s2, np.log(np.maximum(s.m, 1e-3)))]
    def par(s, cal, soft=0.005, eta=0.12, floor=0.0, fric=1.0):
        q = cal[s.w]; return P(LQ[0], LQ[1] - LQ[0], len(R), int(s.w in "LE"), 2 if s.w == "H" else 1, s.a0, q["C"] * fric, q.get("beta", 1e-9), q.get("gam", 1.0), soft, eta, floor, *[ptr(a) for a in s.t])
    def go(s, p, r, u, J, m, marks, nth=4):
        A = [np.ascontiguousarray(np.broadcast_to(a, np.shape(r)), dtype=float) for a in (r, u, J, m)]; mk = np.asarray(marks, float) / GY; out = np.empty((len(A[0]), len(mk))); lib().many(c.byref(p), c.c_long(len(A[0])), *[ptr(a) for a in A], c.c_int(len(mk)), ptr(mk), ptr(out), c.c_int(nth)); return out
    def start(s, size, no, seed=0):
        """clusters with an exponential profile on the sky, half-number radius size; isotropic normal speeds from Jeans; evenly spread quasi-random numbers"""
        from scipy.stats import qmc, norm
        d, m = stars(size, 1.0); sg = jeans(d, s.g); q = np.clip(qmc.Sobol(4, seed=seed).random(no), 1e-4, 1 - 1e-4); r = np.interp(0.995 * q[:, 0], m, R); sr = np.interp(r, R, sg); return r, sr * norm.ppf(q[:, 1]), r * sr * np.sqrt(-2 * np.log(q[:, 2])), q[:, 3]

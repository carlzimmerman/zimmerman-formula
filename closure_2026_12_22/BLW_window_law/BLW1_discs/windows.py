#!/usr/bin/env python3
"""BLW1: the three windows and the H that makes a lone point mass obey g^2/(a0+g) = g_N in each of them.
Pull of H = u^-p on a point mass: g = g_N y^-p k(p), y = g_N/a0. nu(y) - 1 = Int dp N(p) y^-p on 1/2 < Re p < 1, so H(u) - 1 = Int dp N(p)/k(p) u^-p.
kappa = 1/2, 5.41, L* FITTED; footings never pooled; adopts nothing."""
import math, os
import numpy as np
from scipy.special import loggamma, rgamma
SHAPES = ("ball", "gauss", "poisson")
CW = {"ball": 1 / math.pi, "gauss": 1 / math.pi ** 2, "poisson": 16 / math.pi ** 3}      # W_M = CW G M / R^5 * H(u) gives Newton at H = 1
def N(p): return .5 * 4 ** p * np.exp(loggamma(-p) + loggamma(p - .5)) / (-2 * math.sqrt(math.pi))
def k(shape, p):
    p = np.asarray(p, complex)
    if shape == "ball": return 4 ** -p * 2 / ((1 - p) * (2 - p))
    if shape == "gauss": b = (1 - p) / (2 - p); return CW["gauss"] * (2 * math.pi / (2 - p)) ** 1.5 * b * .5 * (b / 2) ** (p - 1.5) * np.exp(loggamma(1.5 - p))
    return 4 ** p * (1 - p) * (1 - 4 * p * p) / np.cos(math.pi * p)
def H_ball(u): u = np.asarray(u, float); q = np.sqrt(u + 16); s = np.sqrt(u); return .5 + q / (2 * s) - 4 / (s * q) - 16 / (s * q ** 3)
def H_mellin(shape, u, sig=None, T=None, n=24001):
    u = np.atleast_1d(np.asarray(u, float)); T = T or (60. if shape != "poisson" else 4000.); n = n if shape != "poisson" else 400001; o = []
    for x in u:
        s = sig or (.6 if x < 1 else .9); t = np.linspace(0, T, n); p = s + 1j * t
        if shape == "poisson": r = .25 * math.sqrt(math.pi) * np.exp(loggamma(-p) - loggamma(1.5 - p)) / ((1 - p) * (1 - 4 * p * p))     # N/k with the growing factors cancelled by hand
        else: r = N(p) / k(shape, p)
        o.append(1 + np.trapz((r * np.exp(-p * math.log(x))).real, t) / math.pi)
    return np.array(o)
def H_poisson_small(u): s = np.sqrt(u); return .5 + math.pi / (4 * s) + math.pi * s / 24        # exact for u <= 1
def H_poisson_large(u):                                                                      # u >= 1: residues at p = 1 (double), 2, 3, ...
    u = np.asarray(u, float); h = 1 + (np.log(u) + 11 / 3 + 2 * math.log(2)) / (12 * u)
    for n in range(2, 120): h = h + .25 * math.sqrt(math.pi) * (-1) ** n * np.exp(-loggamma(n + 1).real) * rgamma(1.5 - n) / ((1 - n) * (1 - 4 * n * n)) * u ** -float(n)
    return h
def H_poisson(u): u = np.asarray(u, float); return np.where(u <= 1, H_poisson_small(np.minimum(u, 1)), H_poisson_large(np.maximum(u, 1)))
def table(shape, lo=-46., hi=46., n=4601):
    """ln u and H on a uniform grid in ln u"""
    lu = np.linspace(lo, hi, n); u = np.exp(lu)
    if shape == "ball": H = H_ball(u)
    elif shape == "poisson": H = H_poisson(u)
    else:
        f = os.path.join(os.environ.get("BLW1_CACHE", "/nonexistent"), f"H_{shape}.npy")
        if os.path.exists(f): H = np.load(f)
        else:
            c = float((1 / k(shape, .5 - 1e-7)).real); H = c / np.sqrt(u) + .5; m = (u > 1e-6) & (u < 1e9)
            H[m] = H_mellin(shape, u[m]); H[u >= 1e9] = 1.
            if os.path.isdir(os.path.dirname(f)): np.save(f, H)
    return lu, H
if __name__ == "__main__":
    print("window: Newton constant, deep constant c in H -> c/sqrt(u), H at u = 1e-4 .. 1e4, least d(uH)/du, least H")
    for s in SHAPES:
        lu, H = table(s); u = np.exp(lu); d = np.gradient(u * H, u); m = (u > 1e-8) & (u < 1e8); print(f"  {s:8s} CW {CW[s]:.6f}  c {float((1 / k(s, .5 - 1e-7)).real):.6f}  k(0) {float(k(s, 1e-9).real):.6f}  H", np.round(np.interp(np.log([1e-4, 1e-2, 1, 10, 100, 1e4]), lu, H), 5), f" min d(uH)/du {d[m].min():.4f}  min H {H.min():.4f}")
    u = np.array([1e-3, .1, 1, 30, 1e3]); print("  ball: Mellin against the closed form", np.abs(H_mellin("ball", u) / H_ball(u) - 1).max())
    u = np.array([1e-3, .03, .5, .99, 1.01, 3, 50, 1e3]); print("  poisson: Mellin against the closed forms", np.abs(H_mellin("poisson", u) / H_poisson(u) - 1).max())
    u = np.array([1e-3, .1, 1, 30, 1e3]); print("  gauss: Mellin on another contour", np.abs(H_mellin("gauss", u, sig=.75) / H_mellin("gauss", u) - 1).max())

#!/usr/bin/env python3
"""SSC1 shared model of NGC 5846-UDG1: stars (deprojected Sersic), the law's pull, the law's own halo, isotropic velocities (Eddington).
Units kpc, km/s, Msun; time unit kpc/(km/s) = 0.9778 Gyr. kappa = 1/2 FITTED; footings never pooled. Adopts nothing."""
import numpy as np
from scipy.integrate import cumulative_trapezoid as ct
G = 4.30091e-6; A0 = {"canonical": 9.3603e-11 * 3.0856776e13, "alt": 1.1312e-10 * 3.0856776e13}; GYR = 1 / 0.9777922
MS, RE, NS = 1.2e8, 1.9, 0.61
r = np.geomspace(1e-3, 200, 6000)
nu = lambda y, a0: 0.5 + np.sqrt(0.25 + a0 / np.maximum(y, 1e-12))          # g = nu(g_N) g_N solves g^2/(a0+g) = g_N
def sersic3d(Re, n=NS):
    """number density (arbitrary unit) of a Sersic profile, Abel inversion, normalised to total 1"""
    b = 2 * n - 1 / 3 + 0.009876 / n; R = r; x = np.geomspace(1e-5, 1, 1500)                      # u from r to infinity: R = r cosh t
    t = np.linspace(0, 12, 3000)[None, :]; out = np.empty(len(R))
    for i in range(0, len(R), 500):
        q = R[i:i + 500, None] * np.cosh(t) / Re; dI = -np.exp(-b * np.minimum(q ** (1 / n), 700)) * b / n * q ** (1 / n - 1) / Re
        out[i:i + 500] = -np.trapezoid(dI, t, axis=1) / np.pi if hasattr(np, "trapezoid") else -np.trapz(dI, t, axis=1) / np.pi
    m = ct(4 * np.pi * R ** 2 * out, R, initial=0); return out / m[-1]
class Model:
    def __init__(s, foot, D=26.5, ms=MS):
        k = D / 26.5; s.foot, s.a0, s.Re, s.M = foot, A0[foot], RE * k, ms * k * k; s.rho = s.M * sersic3d(s.Re); s.m = ct(4 * np.pi * r ** 2 * s.rho, r, initial=0) + 4 / 3 * np.pi * s.rho[0] * r[0] ** 3
        s.gN = G * s.m / r ** 2; s.g = nu(s.gN, s.a0) * s.gN; s.mh = (s.g - s.gN) * r ** 2 / G; s.rhoh = np.maximum(np.gradient(s.mh, r) / (4 * np.pi * r ** 2), 0)
    def psi(s, g, rt): p = ct(g, r, initial=0); return np.interp(rt, r, p) - p
    def eddington(s, dens, g, rt):
        """f(E) for a density in the pull g, energies counted from radius rt"""
        P = s.psi(g, rt); ok = r < rt; Pm, d = P[ok][::-1], dens[ok][::-1]; E = np.linspace(0, Pm[-1], 1200)[1:]; dd = np.gradient(d, Pm); u = np.linspace(0, 1, 1500)[None, :]
        I = np.empty(len(E))
        for i in range(0, len(E), 200): e = E[i:i + 200, None]; I[i:i + 200] = np.trapz(np.interp(e * (1 - u ** 2), Pm, dd) * 2 * np.sqrt(e), u, axis=1)
        f = np.gradient(I, E) / (np.sqrt(8) * np.pi ** 2); return E, f
    def sample(s, n, dens, g, rt, rng):
        ok = r < rt; c = ct(4 * np.pi * r[ok] ** 2 * dens[ok], r[ok], initial=0); rr = np.interp(rng.random(n) * c[-1], c, r[ok]); E, f = s.eddington(dens, g, rt); s.fneg = float((f < 0).mean()); f = np.maximum(f, 0)
        p = np.interp(rr, r, s.psi(g, rt)); w = np.linspace(0, 1, 400); v = np.empty(n)
        for i in range(0, n, 20000):
            q = p[i:i + 20000, None]; pdf = w ** 2 * np.interp(q * (1 - w ** 2), E, f); cdf = np.cumsum(pdf, axis=1); cdf /= cdf[:, -1:]; k = (cdf < rng.random((len(q), 1))).sum(1); v[i:i + 20000] = np.sqrt(2 * q[:, 0]) * w[np.minimum(k, 399)]
        a, b = rng.normal(size=(n, 3)), rng.normal(size=(n, 3)); return a / np.linalg.norm(a, axis=1)[:, None] * rr[:, None], b / np.linalg.norm(b, axis=1)[:, None] * v[:, None]
    def jeans(s, dens, g, rt=60.0):
        q = np.where(r < rt, dens * g, 0); I = ct(q[::-1], r[::-1], initial=0)[::-1] * -1; return np.sqrt(np.maximum(I, 0) / np.maximum(dens, 1e-30))
if __name__ == "__main__":
    for foot in A0:
        M = Model(foot); sg = M.jeans(M.rho, M.g); w = 4 * np.pi * r ** 2 * M.rho; h = np.interp(0.5, M.m / M.M, r); print(foot, "half-mass radius %.2f kpc" % h, "speed at 2, 5 kpc", np.sqrt(np.interp([2, 5], r, M.g * r)).round(1), "g_N/a0 at 2 kpc %.4f" % (np.interp(2, r, M.gN) / M.a0), "star speed along the line of sight %.1f km/s" % np.sqrt(np.trapz(w * sg ** 2, r) / np.trapz(w, r)), "halo mass inside 2, 8 kpc", ["%.2e" % x for x in np.interp([2, 8], r, M.mh)])
        for nm, d, g in (("stars in L", M.rho, M.g), ("halo in H", M.rhoh * 1 / (1 + (r / 7) ** 12), M.g)): E, f = M.eddington(d, g, 10.0); print("  ", nm, "negative part of f:", round(float((f < 0).mean()), 4))

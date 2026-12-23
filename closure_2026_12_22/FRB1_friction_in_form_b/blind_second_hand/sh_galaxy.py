"""Second hand, FRB1: round galaxy with the law's halo. Units kpc, km/s, Msun."""
import numpy as np
from scipy.special import gamma, gammainc
from scipy.optimize import brentq
from scipy.integrate import cumulative_trapezoid

G = 4.30091e-6                       # kpc (km/s)^2 / Msun
KPC = 3.0856776e19                   # m
A0 = {'canonical': 9.3603e-11 * KPC / 1e6, 'alt': 1.1312e-10 * KPC / 1e6}   # (km/s)^2/kpc
GAL = {'A': (1.2e8, 1.9, 0.61), 'B': (1.0e8, 1.2, 0.8), 'C': (1.0e7, 0.7, 0.8)}
GYR = 0.977792                       # 1 kpc/(km/s) in Gyr


class Galaxy:
    def __init__(self, name, foot, halo=1.0):
        self.name, self.foot = name, foot
        self.M, self.Re, self.n = GAL[name]
        self.a0 = A0[foot]
        n = self.n
        self.b = brentq(lambda b: gammainc(2 * n, b) - 0.5, 1e-3, 20)
        # projected profile I = I0 exp(-b (R/Re)^(1/n)), total mass M
        self.I0 = self.M / (2 * np.pi * n * self.Re ** 2 * self.b ** (-2 * n) * gamma(2 * n))
        rg = np.exp(np.linspace(np.log(1e-4 * self.Re), np.log(40 * self.Re), 4000))
        self.lr = np.log(rg)
        self.rho_g = self._deproject(rg)
        # mass inside, exact start from a uniform core
        m = cumulative_trapezoid(4 * np.pi * rg ** 3 * self.rho_g, self.lr, initial=0)
        m += 4 * np.pi / 3 * self.rho_g[0] * rg[0] ** 3
        self.norm = m[-1] / self.M
        self.m_g = m / self.norm
        self.rho_g = self.rho_g / self.norm

    def _deproject(self, r):
        t = np.linspace(0, 1, 1500)[1:]
        out = np.zeros_like(r)
        n, b = self.n, self.b
        for i, ri in enumerate(r):
            # R = r cosh(s); -dI/dR / sqrt(R^2-r^2) dR = -I'(R) ds
            smax = np.arccosh(max(1.0 + 1e-9, (60.0 / b) ** n * self.Re / ri)) if (60.0 / b) ** n * self.Re > ri else 0
            if smax <= 0:
                continue
            s = smax * t ** 1.0
            R = ri * np.cosh(np.concatenate([[0], s]))
            y = (R / self.Re) ** (1 / n)
            dI = self.I0 * np.exp(-b * y) * b * y / (n * R)
            ss = np.concatenate([[0], s])
            out[i] = np.trapz(dI, ss) / np.pi
        return out

    def rho_b(self, r):
        return np.interp(np.log(r), self.lr, self.rho_g, right=0.0)

    def gN(self, r):
        return G * np.interp(np.log(r), self.lr, self.m_g) / np.asarray(r) ** 2

    def g(self, r):
        y = self.gN(r)
        return 0.5 * y + np.sqrt(0.25 * y * y + self.a0 * y)

    def x(self, r):
        return self.g(r) / self.a0

    def q_e(self, r):
        """4 pi G rho_e of the law's halo."""
        r = np.asarray(r, float)
        gN, g = self.gN(r), self.g(r)
        x = g / self.a0
        dgN = 4 * np.pi * G * self.rho_b(r) - 2 * gN / r
        dg = dgN * (1 + x) ** 2 / (x * (2 + x))
        return (dg - dgN) + 2 * (g - gN) / r

    def rho_e(self, r):
        return self.q_e(r) / (4 * np.pi * G)

    def V(self, r):
        return np.sqrt(self.g(r) * r)

    def sigma(self, r):
        """isotropic Jeans speed of a halo of density rho_e in the full pull (runs to 1000 Re)."""
        rg = np.exp(np.linspace(np.log(r), np.log(1000 * self.Re), 4000))
        f = self.rho_e(rg) * self.g(rg) * rg
        tail = self.rho_e(rg[-1]) * self.V(rg[-1]) ** 2 / 2
        return np.sqrt((np.trapz(f, np.log(rg)) + tail) / self.rho_e(r))

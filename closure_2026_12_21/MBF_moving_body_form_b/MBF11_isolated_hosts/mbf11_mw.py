#!/usr/bin/env python3
"""MBF11: the Milky Way's census baryons, COPIED from EFC1 (closure_2026_11_12/EFC1_external_field_convention/efc1.py
lines 17-20 and 40-61: McMillan 2017 discs, gas and bulge as dw1.py / plt1.py; MB15 hot gas), and the record's kernel
nu(y) = 1/(1 - exp(-sqrt(y))) with its inversion (efc1.py lines 63 and 131-141). Not edited in EFC1.
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import math

import numpy as np

TRAPZ = getattr(np, "trapezoid", None) or np.trapz
G, MSUN, KPC = 6.674e-11, 1.989e30, 3.0857e19
PC = KPC / 1000.0
MSUN_PC2 = MSUN / PC ** 2
GYR = 3.15576e16

GAS = {"MB15": (4.3e10, 250.0, 1.5)}


def m_hot(gas, r):
    if gas is None:
        return 0.0
    M, r0, p = GAS[gas]
    return M * (r / r0) ** p


MC = dict(thin=dict(S0=896.0 * MSUN_PC2, Rd=2.50 * KPC, zd=0.300 * KPC, Rm=0.0, vert="exp"),
          thick=dict(S0=183.0 * MSUN_PC2, Rd=3.02 * KPC, zd=0.900 * KPC, Rm=0.0, vert="exp"),
          HI=dict(Sfid=10.0 * MSUN_PC2, Rfid=8.33 * KPC, Rd=7.00 * KPC, zd=0.085 * KPC, Rm=4.0 * KPC, vert="sech2"),
          H2=dict(Sfid=2.0 * MSUN_PC2, Rfid=8.33 * KPC, Rd=1.50 * KPC, zd=0.045 * KPC, Rm=12.0 * KPC, vert="sech2"))
MBULGE, ABULGE = 9.23e9 * MSUN, 0.70 * KPC


def S0_of(c):
    return c["S0"] if "S0" in c else c["Sfid"] / math.exp(-c["Rm"] / c["Rfid"] - c["Rfid"] / c["Rd"])


def sigma_of_R(c, R):
    R = np.maximum(np.asarray(R, float), 1e-6 * KPC)
    return S0_of(c) * np.exp(-c.get("Rm", 0.0) / R - R / c["Rd"])


def zcum(c, n=1201):
    zg = np.linspace(-10 * c["zd"], 10 * c["zd"], n)
    zz = (np.exp(-np.abs(zg) / c["zd"]) / (2 * c["zd"]) if c["vert"] == "exp"
          else 1.0 / np.cosh(zg / (2 * c["zd"])) ** 2 / (4 * c["zd"]))
    cum = np.concatenate([[0.0], np.cumsum((zz[1:] + zz[:-1]) / 2 * np.diff(zg))])
    return zg, cum / cum[-1]


_MS = {}


def M_sph(r_kpc):
    """census baryons inside the sphere of radius r [kg] (EFC1's M_sph, verbatim logic)."""
    if r_kpc not in _MS:
        r = float(r_kpc) * KPC
        tot = MBULGE * r ** 2 / (r + ABULGE) ** 2
        Rg = np.linspace(1e-4 * KPC, min(r, 60 * KPC), 4000)
        h = np.sqrt(np.maximum(r ** 2 - Rg ** 2, 0.0))
        for c in MC.values():
            zg, cum = zcum(c)
            tot += float(TRAPZ(2 * np.pi * Rg * sigma_of_R(c, Rg) * np.interp(h, zg, cum), Rg))
        _MS[r_kpc] = tot
    return _MS[r_kpc]


def g_bar(r_kpc, gas=None):
    """the census's Newtonian pull at r (spherical enclosed mass) [m/s^2]."""
    M = M_sph(r_kpc) + m_hot(gas, r_kpc) * MSUN
    return G * M / (r_kpc * KPC) ** 2


def nu_fw(y):
    return 1.0 / (1.0 - np.exp(-np.sqrt(np.maximum(np.asarray(y, float), 1e-14))))


def nu1(y):
    return float(nu_fw(y))


def actual(e):
    """actual field (units of a0) from a Newtonian source e (units of a0): nu(e) e."""
    return nu1(e) * e if e > 0 else 0.0


def invert(x):
    """Newtonian-equivalent e with nu(e) e = x (EFC1's bisection)."""
    lo, hi = 1e-12, max(x, 1e-12)
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if nu1(mid) * mid < x:
            lo = mid
        else:
            hi = mid
    return math.sqrt(lo * hi)


def r_edge(g, gas=None, lo=0.5, hi=5000.0):
    """radius [kpc] where the census g_bar(r) falls to g (g_bar decreases outward beyond the inner disc)."""
    if g_bar(hi, gas) >= g:
        return float("inf")
    for _ in range(80):
        mid = math.sqrt(lo * hi)
        if g_bar(round(mid, 9), gas) > g:
            lo = mid
        else:
            hi = mid
    return math.sqrt(lo * hi)


def half_mass_radius():
    """radius [kpc] holding half the census total (total read at 1000 kpc)."""
    Mt = M_sph(1000.0)
    lo, hi = 0.1, 100.0
    for _ in range(80):
        mid = math.sqrt(lo * hi)
        if M_sph(round(mid, 9)) < 0.5 * Mt:
            lo = mid
        else:
            hi = mid
    return math.sqrt(lo * hi), Mt

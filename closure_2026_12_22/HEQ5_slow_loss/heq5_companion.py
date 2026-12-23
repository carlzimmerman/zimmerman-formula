#!/usr/bin/env python3
"""HEQ5, no vote: how fast does the slow loss brake a companion that circles in a big halo? Static round halos of the threshold clock, cut at the tidal radius or where the supply ends.
Each bit of the companion's cold charge loses its motion against the common motion of its place: rate (1/tau) rho_host/(rho_host + rho_comp). Ordinary matter is carried along and not slowed.
python3 -B heq5_companion.py -> .out. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os
import sys
HERE5 = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE5, "..", "HEQ4_threshold_halo_forms"))
from heq4_lib import *

out = []


def P(s):
    out.append(s)
    print(s)


def flux(r, M, a0, D0):
    x = gb(M, r) / a0
    return np.maximum(law(x) - x, D0)


def charge(r, M, a0, D0):
    return a0 * r * r * flux(r, M, a0, D0) / G


def rho(r, M, a0, D0):
    e = 1e-3
    return (charge(r * (1 + e), M, a0, D0) - charge(r * (1 - e), M, a0, D0)) / (2 * e * r) / (4 * math.pi * r * r)


def brake(Mh, Ms, d, a0, D0, rmax, X):
    """tidal radius (Jacobi, host as a sphere), share of the companion that is cold, braking time of its speed over tau"""
    if d > rmax:
        return None
    Mt = lambda r, M: M * (r / (r + ah(M))) ** 2 + np.minimum(charge(r, M, a0, D0), X * M)
    lo, hi = 1e-3, d
    for _ in range(60):
        r = math.sqrt(lo * hi)
        lo, hi = (r, hi) if Mt(r, Ms) / r ** 3 > 2 * Mt(d, Mh) / d ** 3 else (lo, r)
    r = np.geomspace(1e-3 * lo, lo, 4000)
    rs, rh = np.where(charge(r, Ms, a0, D0) < X * Ms, rho(r, Ms, a0, D0), 0.), (rho(d, Mh, a0, D0) if charge(d, Mh, a0, D0) < X * Mh else 0.)
    if rh == 0:
        return lo, 0., math.inf
    f = 4 * math.pi * np.trapz(rs * rh / (rs + rh) * r ** 3, np.log(r))
    m = Mt(lo, Ms)
    return lo, min(charge(lo, Ms, a0, D0), X * Ms) / m, m / f


P("companion in a big halo of 6e10 Msun of ordinary matter. Time in which its speed falls by e, over tau")
for foot, a0 in A0.items():
    for y0 in (.13, .08):
        D0 = y0 / (1 + y0)
        for X in (20., 60.):
          for Ms in (1e6, 1e8, 3e9):
            v = []
            for d in (50., 100., 200.):
                rt, cold, T = brake(6e10, Ms, d, a0, D0, 1e4, X)
                v.append(f"{d:.0f} kpc: {T:.1f} (tidal radius {rt:.1f} kpc, cold {cold:.2f})")
            P(f"  {foot} y0 {y0} supply {X:.0f} companion {Ms:.0e}: " + "; ".join(v))
open(os.path.join(HERE5, "heq5_companion.out"), "w").write("\n".join(out) + "\n")

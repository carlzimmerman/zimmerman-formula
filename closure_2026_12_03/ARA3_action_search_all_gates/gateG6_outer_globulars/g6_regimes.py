#!/usr/bin/env python3
"""Where the outer globular clusters sit against the wide binaries, in Arm A's own variables (reported context, not a gate).

For each system: internal Newtonian acceleration y_int = G M(<r) / (r^2 a0) at a stated radius, the external-field ratio
x_e = g_e / a0, Arm A's isolated boost nu_RAR(y_int), and the boost g_e / g_N,e = nu_RAR(y_e) that the external field itself carries
(y_e from x_e = y_e nu_RAR(y_e)); when x_e dominates, the internal problem is quasi-Newtonian with G boosted by about that. Globular
inputs are D10's (CFG332 L_V, r_h,l, R_GC; Ups_V = 1.6; Plummer mass inside r = a is M / 2^(3/2)); the MW field is Arm A's
law on D10's E_mid Hernquist baryons. Wide binaries: total mass 1.5 Msun at s = 3, 10, 30 kAU in the prereg's primary field
1.778e-10 m/s^2.  Run: python3 g6_regimes.py   (prints a table and one check line; < 1 s)
kappa = 1/2 FITTED. Footings never pooled. Adopts nothing."""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
G, Msun, kpc, PC, AU = 6.674e-11, 1.989e30, 3.0857e19, 3.0857e16, 1.495978707e11
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
GE_WB = 1.778e-10


def nu(y):
    return 1.0 / (-np.expm1(-np.sqrt(y)))


def ext_boost(xe):
    """nu_RAR(y_e) with y_e solving y_e nu_RAR(y_e) = x_e (bisection in log y)."""
    lo, hi = 1e-12, xe
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        lo, hi = (mid, hi) if mid * nu(mid) < xe else (lo, mid)
    return float(nu(math.sqrt(lo * hi)))


CL = json.load(open(os.path.join(REPO, "campaign_fresh_gravity", "CFG332_globulars_three_routes", "cfg332_globulars_results.json")))
out = []
for foot, a0 in A0.items():
    print(f"[{foot}] a0 = {a0:.4e} m/s^2")
    print(f"  {'system':28s} {'y_int':>8s} {'x_e':>7s} {'nu(y_int)':>10s} {'nu(y_e)':>8s}")
    for s_kau in (3, 10, 30):
        y = G * 1.5 * Msun / (s_kau * 1e3 * AU) ** 2 / a0; xe = GE_WB / a0
        print(f"  {'wide binary s = %d kAU' % s_kau:28s} {y:8.3f} {xe:7.3f} {nu(y):10.3f} {ext_boost(xe):8.3f}")
        out.append(("WB", foot, s_kau, y, xe))
    for g in CL["clusters"]:
        M = 1.6 * g["LV"] * Msun; a = g["rhl"] * PC
        y = G * M / 2 ** 1.5 / a ** 2 / a0
        gN = G * 6e10 * Msun / (g["RGC"] * kpc + 3 * kpc) ** 2; xe = float(nu(gN / a0) * gN / a0)
        print(f"  {g['name'] + ' (r = a, Ups 1.6)':28s} {y:8.3f} {xe:7.3f} {nu(y):10.3f} {ext_boost(xe):8.3f}")
        out.append((g["name"], foot, 0, y, xe))
wb_min = min(o[4] for o in out if o[0] == "WB"); gc_max = max(o[4] for o in out if o[0] != "WB")
ok = gc_max < 0.25 and wb_min > 1.5
print(f"CHECK {'PASS' if ok else 'FAIL'}: every globular x_e ({gc_max:.3f} max) is below 0.25 and every wide-binary x_e ({wb_min:.3f} min) above 1.5 "
      "(the globulars sit an order of magnitude deeper in the external-field variable than the wide binaries)")
sys.exit(0 if ok else 1)

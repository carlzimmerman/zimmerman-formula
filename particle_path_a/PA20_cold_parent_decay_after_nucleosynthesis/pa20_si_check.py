#!/usr/bin/env python3
"""PA20, after the result: D1's edge, the needed number and D5's speeds from SI constants alone.
Imports nothing from PA19 or pa20.py. Reads only the need, the window top and x_max from pa20_stage2.json.
Usage: python3 -I -B pa20_si_check.py"""
import json, math, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
hbar, kB, c, G, eV = 1.054571817e-34, 1.380649e-23, 299792458.0, 6.67430e-11, 1.602176634e-19
Mpc = 3.0856775814913673e22; Tnu = (4 / 11) ** (1 / 3) * 2.7255
rhoc_h2 = 3 * (1e5 / Mpc) ** 2 / (8 * math.pi * G)                       # kg / m^3
rho_b = 0.1196 / 5.41 * rhoc_h2 * c ** 2                                 # J / m^3, baryons today
rho1_0 = 7 * math.pi ** 2 / 120 * (kB * Tnu) ** 4 / (hbar * c) ** 3      # J / m^3, one thermal species today
J = json.load(open(os.path.join(HERE, "pa20_stage2.json"))); out = []
for f in ("canonical", "alt"):
    d = J["per_foot"][f]; m = d["m_top"] * eV / c ** 2; x0 = d["x_max"]
    n = d["need"] * rho_b / (m * c ** 2)                                 # fermions per m^3 today
    pF = hbar * (6 * math.pi ** 2 * n) ** (1 / 3); zF1 = m * c / pF; af = pF / (x0 * m * c)
    p = np.linspace(0.0, x0 * m * c, 2_000_001); E = np.sqrt((p * c) ** 2 + (m * c ** 2) ** 2)
    integ = lambda y: float(np.sum((y[1:] + y[:-1]) * np.diff(p)) / 2)
    threeP = integ(p ** 2 * (p * c) ** 2 / E) / (2 * math.pi ** 2 * hbar ** 3)      # Q = 1 states, sea full to p0, at the end of the decay
    nphys = integ(p ** 2) / (2 * math.pi ** 2 * hbar ** 3)
    count = threeP / (rho1_0 / af ** 4)
    xz = 3.0 / zF1; u = np.linspace(0.0, xz, 200_001); b2 = float(np.sum(u[1:] ** 4 / (1 + u[1:] ** 2) * np.diff(u))) * 3 / xz ** 3
    line = (f"[{f}] needed number {n / 1e6:.3f} per cm^3 (lane {d['n_cm3']:.3f}); 1 + z_F {zF1:.1f} (lane {d['one_plus_zF']:.1f}); number at the end of the decay over the needed number {nphys * af ** 3 / n:.9f}; "
            f"pressure count at x_max = {x0:.4f}: {count:.6f} (the line is 0.3); top speed today {c / 1e3 / zF1:.3f} km/s; sigma at z = 2 {c / 1e3 * math.sqrt(b2 / 3):.2f} km/s (lane {d['D5']['sigma_z']['2.0']:.2f})")
    print(line); out.append(line)
open(os.path.join(HERE, "pa20_si_check.out"), "w").write("\n".join(out) + "\n")

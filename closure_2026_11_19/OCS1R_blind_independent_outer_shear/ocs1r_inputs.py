#!/usr/bin/env python3
"""OCS1R external cluster inputs (FROZEN_CRITERIA.md): M500 (SZ, hydrostatic scale), R500, M_gas500 from FR1's frozen lines.
Writes ext_clusters.json (the list the form B driver reads). No model, no data comparison here."""
import json, math, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
G, MSUN, MPC = 6.67430e-11, 1.98847e30, 3.0856775814913673e22
RNAT = 5.2715
LINES = {"H": (-0.1213, 0.2192), "Hm": (-0.1213 - 0.04, 0.2192), "Hp": (-0.1213 + 0.04, 0.2192), "W": (-0.3209, 0.2629)}
def rho_c(z, Om, h=0.7):
    H = 100e3 * h / MPC * math.sqrt(Om * (1 + z) ** 3 + 1 - Om); return 3 * H * H / (8 * math.pi * G)      # kg/m^3
def r500(M, z, Om): return (3 * M * MSUN / (4 * math.pi * 500 * rho_c(z, Om))) ** (1 / 3) / MPC           # Mpc
def mgas(M, line):
    a, b = LINES[line]; return 10 ** (a + b * (math.log10(M) - 14.5)) * M / (1 + RNAT)
# gas variants: (line, mass used) ; mass "SZ" = hydrostatic scale, "WL" = lensing-calibrated
VAR = {"H": ("H", "SZ"), "Hm": ("Hm", "SZ"), "Hp": ("Hp", "SZ"), "HWL": ("H", "WL"), "WWL": ("W", "WL")}
PL = [("G068.61-46.60", 0.059, 1.93), ("G071.39+59.54", 0.291, 5.87), ("G080.64+64.31", 0.502, 5.23), ("G083.14+66.57", 0.089, 2.07),
      ("G083.85-55.43", 0.302, 4.92), ("G087.03-57.37", 0.278, 7.33), ("G089.46-58.09", 0.270, 5.18), ("G099.57-58.64", 0.092, 2.24),
      ("G167.98-59.95", 0.139, 4.31), ("G174.40-57.33", 0.184, 3.96), ("G223.47+26.85", 0.327, 5.27), ("G225.48+29.41", 0.203, 4.60),
      ("G228.50+34.95", 0.270, 5.78), ("G231.79+31.48", 0.332, 4.87), ("G232.84+38.13", 0.151, 3.43), ("G233.68+36.14", 0.357, 5.48),
      ("G235.96+38.21", 0.499, None), ("G273.59+63.27", 0.134, 5.54), ("G286.39+64.06", 0.229, 4.10)]
med = float(np.median([m for _, _, m in PL if m is not None]))
L = []
for nm, z, m in PL:
    for v, (line, mk) in VAR.items():
        Msz = (med if m is None else m) * 1e14 / 0.7; M = Msz / 0.73 if mk == "WL" else Msz
        L.append(dict(set="Planck", name=nm, z=z, missing_mass=m is None, var=v, M500=M, R500=r500(M, z, 0.3), Mg500=mgas(M, line), wtag="pt"))
ACT = [("z0.092-0.445", 0.324, 2.41, 1.3, (0.092, 0.445)), ("z0.445-0.695", 0.567, 2.39, 1.6, (0.445, 0.695)), ("z0.695-1.180", 0.878, 2.09, 1.6, (0.695, 1.180))]
xg, wg = np.polynomial.hermite_e.hermegauss(7); wg = wg / wg.sum()
for nm, ze, msz, rat, (z0, z1) in ACT:
    for v, (line, mk) in VAR.items():
        Mmean = msz * 1e14 / 0.7 * (rat if mk == "WL" else 1.0)
        pts = [("single", ze, Mmean, 1.0)]
        s = 0.3; pts += [(f"lnM{k}", ze, Mmean * math.exp(-s * s / 2 + s * x), float(w)) for k, (x, w) in enumerate(zip(xg, wg))]
        pts += [(f"z{k}", float(zz), Mmean, 0.2) for k, zz in enumerate(np.linspace(z0, z1, 7)[1:-1])]
        for tag, z, M, w in pts:
            L.append(dict(set="ACT", name=nm, z=z, var=v, M500=M, R500=r500(M, z, 0.279), Mg500=mgas(M, line), wtag=tag, w=w))
json.dump(L, open(os.path.join(HERE, "ext_clusters.json"), "w"), indent=0)
print(len(L), "items; Planck median M_SZ", med)
for q in L[:5] + [x for x in L if x["set"] == "ACT" and x["wtag"] == "single" and x["var"] == "H"]: print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in q.items()})

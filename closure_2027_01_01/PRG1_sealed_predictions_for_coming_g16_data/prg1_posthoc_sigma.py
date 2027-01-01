#!/usr/bin/env python3
"""PRG1 POST_HOC check (DEPARTURES D3), written after sabotage S5 was seen not to bite: the Sigma(<z) integral on a field
whose source is known, a Newtonian Plummer sphere (M = 1e10 Msun, b = 1 kpc), where the radial term is large.
Sigma(<z) from the field (prg1.kz_sigma, unchanged) against the column of the Plummer density by direct quadrature.
Line 1e-3 relative; with the radial term doubled (S5) it must miss by more than 1 %. Cannot turn the lane's word.
    nice python3 -B prg1_posthoc_sigma.py
"""
import math, os, sys
sys.argv = [sys.argv[0], "checks"]
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from scipy.integrate import quad
import prg1 as P
M, b = 1e10, 1.0
def fn(R, z):
    R = np.asarray(R, float); z = np.asarray(z, float); q = (R * R + z * z + b * b) ** 1.5
    return -P.G * M * R / q * P.ACC, -P.G * M * z / q * P.ACC
rho = lambda R, z: 3 * M / (4 * math.pi * b ** 3) * (1 + (R * R + z * z) / b ** 2) ** -2.5
out = []; ok = True; bite = True
for R, z in ((0.5, 0.5), (2.0, 1.0), (3.0, 2.0), (8.122, 1.1)):
    col = quad(lambda zz: rho(R, zz), -z, z, epsabs=0, epsrel=1e-12)[0] / 1e6
    K, S = P.kz_sigma(fn, R, z); K5, S5 = P.kz_sigma(fn, R, z, radial_factor=2.0)
    e, e5 = abs(S / col - 1), abs(S5 / col - 1); ok &= e < 1e-3; bite &= e5 > 0.01
    out.append(f"R {R} z {z}: column {col:.6f}, Sigma from the field {S:.6f} (rel {e:.1e}), K_z/2piG {K:.4f}; radial term doubled {S5:.6f} (rel {e5:.1e})")
out.append(f"{'PASS' if ok else 'FAIL'} Plummer column within 1e-3; S5 {'BITES' if bite else 'DOES NOT BITE'} (more than 1 % off at every point)")
print("\n".join(out)); open(os.path.join(HERE, "prg1_posthoc_sigma.out"), "w").write("\n".join(out) + "\n")

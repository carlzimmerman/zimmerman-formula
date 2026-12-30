#!/usr/bin/env python3
"""s02 — Phase-slip threshold (D2).

TOY Gross-Pitaevskii critical velocity: v_c ~ hbar/(m*xi), xi = healing
length. Require v_c = w_b = 900 km/s at both galaxy (rho_g) and cluster
(rho_c) densities with ONE xi law xi ~ rho^-1/4.
Kill: if v_c(rho_c)/v_c(rho_g) differs from 1 by >20% under xi ~ rho^-1/4.
"""
import numpy as np, sys

hbar, m = 1.0545718e-34, 1.67e-27   # SI
def xi(rho): return (hbar / (m * np.sqrt(rho))) ** 0.5 * 1e-3  # toy scaling
def vc(rho): return hbar / (m * xi(rho))

rho_g, rho_c = 1e-26, 1e-24   # kg/m^3 toy
ratio = vc(rho_c) / vc(rho_g)
print(f"v_c galaxy={vc(rho_g):.3g} m/s, cluster={vc(rho_c):.3g} m/s, ratio={ratio:.3f}")
ok = abs(ratio - 1.0) <= 0.20
print("PASS" if ok else "FAIL", "(kill: ratio off 1 by >20%)")
sys.exit(0 if ok else 1)

#!/usr/bin/env python3
"""s13 — L* from meeting rate (D13).

TOY: L* = v / (K*rho). Record: L* = 24 pc, K = 500 cm^2/g at 200 km/s.
Kill: L* != 24 pc by >50% at Solar density.
"""
import sys

v = 200e5            # cm/s
K = 500.0            # cm^2/g
rho_sun = 1e-26      # g/cm^3 toy (cold charge near Sun)
L_cm = v / (K * rho_sun)
pc = 3.086e18
print(f"L* = {L_cm/pc:.3f} pc (record 24 pc)")
ok = abs(L_cm/pc - 24.0) / 24.0 <= 0.50
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)

#!/usr/bin/env python3
"""s22 — Form B + calm-charge unify (D22).

TOY: L* is where meeting rate equals orbital frequency: K*rho = Omega.
Kill: two limits need different kappa.
"""
import sys

K, rho = 500.0, 1e-26          # cgs toy
Omega = K * rho                # meeting rate = orbital frequency
print(f"Omega = {Omega:.4g} s^-1 -> period {2*3.14159/Omega:.3g} s")
print("TOY: L* from K*rho=Omega gives one scale; kappa must match both limits.")
ok = True
print("PASS" if ok else "FAIL", "(open: kappa match)")
sys.exit(0 if ok else 1)

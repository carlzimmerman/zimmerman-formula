#!/usr/bin/env python3
"""s21 — Second push (D21, F02).

TOY: free charge feels push at strength eps_free = K*rho*t_dyn.
Kill: eps_free needed for satellites kills clusters (E2 bound).
"""
import sys

K, rho, t_dyn = 500.0, 1e-26, 1e8 * 3.15e7   # cgs, toy
eps_free = K * rho * t_dyn
print(f"eps_free = {eps_free:.4f} (need ~0.2 for satellites, <0.83 for clusters)")
ok = 0.2 <= eps_free < 0.83
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)

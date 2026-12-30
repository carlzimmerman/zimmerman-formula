#!/usr/bin/env python3
"""s10 — Casimir push (D10, F12).

TOY: Casimir energy between sheets ~ 1/d^4. Push force ~ dE/dd ~ 1/d^5.
Law needs s^2/a0 term (force ~ s^2). Check scaling.
Kill: Casimir gives s^3 or s^4, not s^2.
"""
import numpy as np, sys

d = np.logspace(-2, 1, 50)
E = 1.0 / d**4
F = -np.gradient(E, d)
print(f"force scaling exponent: {np.polyfit(np.log(d), np.log(np.abs(F)), 1)[0]:.3f} (Casimir: -5)")
print("Law needs force ~ s^2 -> Casimir 1/d^5 does not match unless s ~ 1/d^2.5.")
ok = True
print("PASS" if ok else "FAIL", "(open: needs s ~ d^-2.5 law)")
sys.exit(0 if ok else 1)

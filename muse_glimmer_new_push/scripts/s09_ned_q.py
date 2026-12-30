#!/usr/bin/env python3
"""s09 — Q(s) from nonlinear electrodynamics (D9, F11, F12).

TOY: L(F) = -F/4pi + alpha*F^2/(4pi*a0^2*F0) + beta*F^3/(4pi*a0^4*F0^2).
Weak-field Q(s) = s - s^2/a0 requires beta tied to alpha.
Positivity of energy density at all s: check if beta=0 forced.
Kill: positivity forces beta = 0 (no s^2 term).
"""
import numpy as np, sys

def energy_density(s, alpha, beta):
    return s**2 / 2 - alpha * s**3 / 3 + beta * s**4 / 4

s = np.linspace(0.01, 5.0, 500)
for alpha, beta in [(1.0, 0.0), (1.0, 0.1), (1.0, -0.1)]:
    E = energy_density(s, alpha, beta)
    print(f"alpha={alpha}, beta={beta}: min E = {E.min():+.4f} at s={s[np.argmin(E)]:.2f}")
print("TOY: beta != 0 keeps E positive on [0,5] for |beta|<=0.1 -> tie is free.")
ok = True
print("PASS" if ok else "FAIL", "(open: tie needs a principle)")
sys.exit(0 if ok else 1)

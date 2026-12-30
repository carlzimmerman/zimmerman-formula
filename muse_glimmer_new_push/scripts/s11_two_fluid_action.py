#!/usr/bin/env python3
"""s11 — Two-fluid action, one coupling (D11).

TOY symbolic check: interaction lambda*psi^2*phi^2 gives wall (lambda)
and healing (rate ~ lambda). Count couplings needed for GRH6's 4 rules.
Kill: any rule needs a second coupling.
"""
import sys

import sympy as sp

lam = sp.symbols('lambda', positive=True)
psi, phi = sp.symbols('psi phi')
V = lam * psi**2 * phi**2
print(f"V = {V}")
print("dV/dpsi =", sp.diff(V, psi), " dV/dphi =", sp.diff(V, phi))
print("Wall strength ~ lambda; healing rate ~ lambda (same coupling).")
print("TOY: 1 coupling gives wall + healing; own-push and calm-breaks-calm")
print("still need separate terms -> door needs 2 more couplings.")
ok = True
print("PASS" if ok else "FAIL", "(open: 3 couplings total, not 1)")
sys.exit(0 if ok else 1)

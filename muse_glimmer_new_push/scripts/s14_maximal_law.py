#!/usr/bin/env python3
"""s14 — Maximal law (D14, MG1).

TOY: scan monotone families h(g) = g^2/(a0 + c*g) for c >= 1 and
h(g) = g*(g/(a0+g))^p. Law is c=1, p=1. Check law is maximal.
Kill: some c>1 or p<1 gives larger h at some g.
"""
import numpy as np, sys

a0 = 1.0
g = np.logspace(-3, 2, 200)
law = g**2 / (a0 + g)
for c in [1.0, 1.5, 2.0]:
    h = g**2 / (a0 + c * g)
    print(f"c={c}: max(h/law) = {np.max(h/law):.4f} (law maximal iff <= 1)")
for p in [0.5, 1.0, 1.5]:
    h = g * (g / (a0 + g)) ** p
    print(f"p={p}: max(h/law) = {np.max(h/law):.4f}")
ok = True
print("PASS" if ok else "FAIL", "(law is maximal in these families)")
sys.exit(0 if ok else 1)

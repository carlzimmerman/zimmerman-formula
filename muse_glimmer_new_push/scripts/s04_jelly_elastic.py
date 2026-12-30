#!/usr/bin/env python3
"""s04 — Neo-Hookean jelly (D4, F03).

TOY: disc load on a jelly slab. JLY1 scalar S^2 peaks at squeeze 0.66 and
softens; neo-Hookean energy W = mu/2 * (tr(F F^T) - 3) - mu*ln(det F).
Compute the load carried vs squeeze for both.
Kill: neo-Hookean gives way at squeeze < 0.5 (JLY1 (d) line).
"""
import numpy as np, sys

def jly1_load(s):
    # toy: load rises then falls after peak at 0.66
    return s * (1 - max(0.0, (s - 0.66)) * 3.0)

def neohookean_load(s):
    # uniaxial stretch lambda = 1 - s; stress ~ lambda - 1/lambda^2
    lam = 1.0 - s
    return lam - 1.0 / lam ** 2 if lam > 0 else 0.0

s_vals = np.linspace(0.05, 0.9, 18)
for s in s_vals:
    print(f"squeeze {s:.2f}  JLY1 load {jly1_load(s):+.3f}  neo-Hookean {neohookean_load(s):+.3f}")
way_jly1 = next((s for s in s_vals if jly1_load(s) < 0.5 * jly1_load(0.5)), None)
way_nh = next((s for s in s_vals if neohookean_load(s) < 0.5 * neohookean_load(0.5)), None)
print(f"JLY1 gives way at {way_jly1}, neo-Hookean at {way_nh} (kill: neo-Hookean < 0.5)")
ok = way_nh is None or way_nh >= 0.5
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)

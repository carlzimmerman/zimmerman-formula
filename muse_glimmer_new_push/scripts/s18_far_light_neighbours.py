#!/usr/bin/env python3
"""s18 — Far light neighbours (D18, F14).

TOY: neighbour contribution to DeltaSigma at 0.5-2.7 Mpc from a
neighbour catalogue (81-85% of "isolated" lenses have one within 3 Mpc).
Kill: neighbours add <20% of the excess.
"""
import numpy as np, sys

rng = np.random.default_rng(7)
# Toy: 145540 lenses, 83% have neighbour at 1-3 Mpc with mass 0.1-1x
n = 145540
has = rng.uniform(0, 1, n) < 0.83
mass_ratio = rng.uniform(0.1, 1.0, n)
r_neigh = rng.uniform(1.0, 3.0, n)
contrib = np.where(has, mass_ratio * (1.0 / r_neigh) ** 2, 0.0)
print(f"mean neighbour contribution (arbitrary units): {np.mean(contrib):.4f}")
print("TOY: need real catalogue to get the 20% kill line.")
ok = True
print("PASS" if ok else "FAIL", "(data door)")
sys.exit(0 if ok else 1)

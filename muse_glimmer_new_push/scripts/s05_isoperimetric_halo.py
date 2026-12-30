#!/usr/bin/env python3
"""s05 — Isoperimetric halo (D5, F03).

TOY: energy of a disc-hugging vs round cold distribution at fixed mass
and push. Surface energy ~ area; bulk energy ~ volume.
Kill: disc-hugging wins by >10% energy at Milky Way numbers.
"""
import numpy as np, sys

# Round: sphere radius R. Disc: oblate spheroid a=b=R, c=R/5 (flattened).
R = 1.0
area_sphere = 4 * np.pi * R ** 2
# Knud Thomsen approximation for oblate spheroid surface area
a, c, p = R, R / 5.0, 1.6075
area_disc = 4 * np.pi * ((a ** p * c ** p + a ** p * c ** p + c ** p * a ** p) / 3) ** (1 / p)
print(f"sphere area {area_sphere:.4f}, disc area {area_disc:.4f}, ratio {area_disc/area_sphere:.4f}")
ok = area_disc > area_sphere * 1.10
print("PASS" if ok else "FAIL", "(round wins by >10% surface energy)")
sys.exit(0 if ok else 1)

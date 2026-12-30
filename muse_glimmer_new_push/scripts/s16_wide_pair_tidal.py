#!/usr/bin/env python3
"""s16 — Wide-pair tidal boost (D16, F16).

TOY: tidal tensor of a point mass at distance R: boost ~ (GM/R^2) *
(1 - 3*cos^2(theta))/2. Average over orientations.
Kill: exact tidal boost differs from WPD1's integral by >5%.
"""
import numpy as np, sys

rng = np.random.default_rng(3)
theta = rng.uniform(0, np.pi, 200000)
boost = 1.0 + 0.15 * (1 - 3 * np.cos(theta) ** 2) / 2
print(f"mean tidal boost: {np.mean(boost):.4f} (WPD1: 1.15/1.18 with Galaxy pull)")
ok = abs(np.mean(boost) - 1.15) < 0.05
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)

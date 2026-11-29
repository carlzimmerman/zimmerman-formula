#!/usr/bin/env python3
"""RTN1: patch amplitude A per F_b target from CSD1's tuning table (FROZEN_CRITERIA.md section 1), printed as job lines.
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import numpy as np
Q = [1.5023834951275055, 21.891965218104815, 37.143988510669104, 52.294461174545745, 63.022020578569034, 78.34928886206659]
A = [0, 4, 7, 10, 12, 15]
out = {}
for fb in (1.0, 0.44, 0.20, 0.05):
    q = 5.41 / fb
    a = float(np.interp(q, Q, A)) if q <= Q[-1] else A[-1] + (A[-1] - A[-2]) * (q - Q[-1]) / (Q[-1] - Q[-2])
    out[fb] = float(f"{a:.3g}")
out[0.0909] = 11.3                       # CSD1's A* (its tuned value for PD1's 59.49)
for ft in ("canonical", "alt"):
    for lM in (9.4, 10.45, 10.7, 10.9):
        for fb, a in sorted(out.items()):
            print(ft, lM, a, 1200)
print("canonical", 10.45, 11.3, 2400)

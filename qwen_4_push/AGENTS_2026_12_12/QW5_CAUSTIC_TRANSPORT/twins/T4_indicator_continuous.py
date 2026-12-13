#!/usr/bin/env python3
"""TWIN T4 — the indicator treated as continuous in `R`.  Must exit 1 with the catching
numbers.

The mutant claims `Q(R + eps) = Q(R)` for all `eps > 0`.  A shell sits exactly at
`R + eps`; the inclusive convention counts it, so the charge misses by the atom mass
(absolute and relative above the frozen thresholds).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import qw5_ct_lib as L

m = np.array([1.0])
r = np.array([1.0])               # the atom sits at R + eps
R, eps = 0.5, 0.5
Q_R = L.enclosed(m, r, R)
Q_Rp = L.enclosed(m, r, R + eps)
miss = Q_Rp - Q_R
rel = miss / Q_Rp
print(f"T4 atom of mass 1 at r = 1.0, R = 0.5, eps = 0.5: Q(R) = {Q_R:.6f}, "
      f"Q(R+eps) = {Q_Rp:.6f}")
print(f"T4 miss = {miss:.6f} (the atom mass), relative = {rel:.6f}")
print(f"T4 frozen thresholds |miss| >= 1e-6 and rel >= 0.5: "
      f"{abs(miss):.6f} >= 1e-6 and {rel:.6f} >= 0.5 -> caught"
      if abs(miss) >= 1e-6 and rel >= 0.5 else "T4 NOT CAUGHT")
print("T4 FAILS ON CONTENT: the indicator in R jumps by the atom mass; it is not continuous")
sys.exit(1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

#!/usr/bin/env python3
"""TWIN T3 — the strict-inside convention.  Must exit 1 with the catching numbers.

`Q_strict = sum_{r_i < R} m_i` drops the atom on the surface.  A configuration with the
(fold) shell on the surface and one interior shell: the strict charge misses the ledger
by exactly the surface shell's mass, relative error above the frozen 0.5.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import qw5_ct_lib as L

m = np.array([1.0, 0.5])          # the fold shell (on the surface), one interior shell
r = np.array([1.0, 0.5])
R = 1.0
Q_incl = L.enclosed(m, r, R)
Q_strict = L.enclosed_strict(m, r, R)
miss = Q_incl - Q_strict
rel = miss / Q_incl
print(f"T3 surface shell mass 1, interior 0.5, R = 1: Q_inclusive = {Q_incl:.6f}, "
      f"Q_strict = {Q_strict:.6f}")
print(f"T3 miss = {miss:.6f} (exactly the surface shell's mass), relative = {rel:.6f}")
print(f"T3 frozen relative threshold 0.5: {rel:.6f} >= 0.5 -> caught" if rel >= 0.5 else "T3 NOT CAUGHT")
print("T3 FAILS ON CONTENT: the strict convention drops the atom on the surface")
sys.exit(1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

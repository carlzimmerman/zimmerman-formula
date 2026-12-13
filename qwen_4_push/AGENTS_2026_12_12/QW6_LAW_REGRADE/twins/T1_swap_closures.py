#!/usr/bin/env python3
"""T1 — swap the closures back: assert the QUAD root is the CAN root.  Must FAIL on content."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE)
sys.path.insert(0, LANE)
import law_closures as LC
a0 = LC.A0["canonical"]
r_can = LC.g_can(a0, a0) / a0
r_quad = LC.g_quad(a0, a0) / a0
ok = abs(r_quad - r_can) < 1e-12
print(f"T1 assert nu_QUAD(1) == nu_CAN(1): {r_quad} vs {r_can} -> {'PASSED (criteria wrong)' if ok else 'FAILS AS REQUIRED'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

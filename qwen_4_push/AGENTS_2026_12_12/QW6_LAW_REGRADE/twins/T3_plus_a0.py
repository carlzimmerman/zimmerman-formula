#!/usr/bin/env python3
"""T3 — use g = gbar + a0 for QUAD (the CAN high-g limit mislabelled).  Must FAIL on I1/I2."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE)
sys.path.insert(0, LANE)
import law_closures as LC
a0 = LC.A0["canonical"]
r = LC.g_quad(a0, a0) / a0
ok = abs(r - 2.0) < 1e-12          # gbar + a0 at gbar=a0 gives 2 a0
print(f"T3 assert g_QUAD(a0)=2a0 (gbar+a0): got {r:.6f} -> {'PASSED (criteria wrong)' if ok else 'FAILS AS REQUIRED'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

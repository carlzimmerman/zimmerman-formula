#!/usr/bin/env python3
"""T2 — drop a0/2: a hybrid g = gbar + a0/2 at high g with the CAN deep term, asserted to be QUAD.
Must FAIL on content (the QUAD deep term is sqrt(a0 gbar), not the CAN first correction)."""
import os, sys, math
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE)
sys.path.insert(0, LANE)
import law_closures as LC
a0 = LC.A0["canonical"]
gb = 10.0 * a0
hybrid = gb + 0.5 * a0
quad = LC.g_quad(gb, a0)
ok = abs(hybrid - quad) / quad < 1e-6
print(f"T2 hybrid gbar+a0/2 = {hybrid:.6e} vs QUAD {quad:.6e} -> {'PASSED (criteria wrong)' if ok else 'FAILS AS REQUIRED'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

#!/usr/bin/env python3
"""T7 — a sixteen-row card (drop G16).  Must FAIL on the frozen 17-row sum."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE)
J = json.load(open(os.path.join(LANE, "QW6_LAW_REGRADE_results.json")))
n = len(J["rows"])
ok = n == 16
print(f"T7 row count in the results: {n} (must be 17) -> {'PASSED (criteria wrong)' if ok else 'FAILS AS REQUIRED'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

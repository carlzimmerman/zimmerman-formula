#!/usr/bin/env python3
"""T4 — pool the footings: average canonical and alt A5 and assert one number.  Must FAIL on C3."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE)
J = json.load(open(os.path.join(LANE, "QW6_LAW_REGRADE_results.json")))
a5 = J["rows"]["G0b"]["can"]["canonical"]["A5"]; a5a = J["rows"]["G0b"]["can"]["alt"]["A5"]
pooled = 0.5 * (a5 + a5a)
ok = abs(pooled - a5) < 1e-15 and abs(pooled - a5a) < 1e-15   # only if the footings were equal
print(f"T4 pooled A5 {pooled:.6f} vs canonical {a5:.6f} / alt {a5a:.6f} -> {'PASSED (criteria wrong)' if ok else 'FAILS AS REQUIRED'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

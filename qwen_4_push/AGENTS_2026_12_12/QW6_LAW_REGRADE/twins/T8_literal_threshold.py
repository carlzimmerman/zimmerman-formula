#!/usr/bin/env python3
"""T8 — use the literal 10/5/2 as the adopted tally.  Must FAIL on C2's adopted/literal separation."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE)
J = json.load(open(os.path.join(LANE, "QW6_LAW_REGRADE_results.json")))
t = J["tallies"]["CAN"]["canonical"]
ok = (t["PASSES"], t["FAILS"], t["NOT_DECIDED"]) == (10, 5, 2)
print(f"T8 adopted CAN tally {(t['PASSES'], t['FAILS'], t['NOT_DECIDED'])} vs literal (10,5,2) "
      f"-> {'PASSED (criteria wrong)' if ok else 'FAILS AS REQUIRED'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

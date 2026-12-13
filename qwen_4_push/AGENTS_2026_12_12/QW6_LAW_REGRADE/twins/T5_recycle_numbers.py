#!/usr/bin/env python3
"""T5 — recycle the CAN numbers under the QUAD label: assert the QUAD G12 delta is the CAN delta.
Must FAIL on content."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE)
J = json.load(open(os.path.join(LANE, "QW6_LAW_REGRADE_results.json")))
dc = J["rows"]["G12"]["can"]["canonical"]["delta"]; dq = J["rows"]["G12"]["quad"]["canonical"]["delta"]
ok = abs(dq - dc) < 1e-12
print(f"T5 QUAD delta - CAN delta = {dq - dc:+.6f} (must be nonzero) -> {'PASSED (criteria wrong)' if ok else 'FAILS AS REQUIRED'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

#!/usr/bin/env python3
"""C2 — the canonical tally must be the record's 10/4/2/1 on each footing (control, must PASS)."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(os.path.dirname(HERE))
J = json.load(open(os.path.join(LANE, "QW6_LAW_REGRADE_results.json")))
ok = True
for f in ("canonical", "alt"):
    t = J["tallies"]["CAN"][f]
    want = (10, 4, 2, 1)
    got = (t["PASSES"], t["FAILS"], t["NOT_DECIDED"], t["NO_GO"])
    ok &= got == want and t["total"] == 17
    print(f"C2 CAN [{f}] {got} total {t['total']} (want {want}, 17)")
print("CONTROL PASS" if ok else "CONTROL FAIL")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

#!/usr/bin/env python3
"""C6 — the law-occurrence scan agrees with the class table (control, must PASS)."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(os.path.dirname(HERE))
J = json.load(open(os.path.join(LANE, "QW6_LAW_REGRADE_results.json")))
scan = J["law_scan"]
drows = [r for r, v in J["rows"].items() if v["cls"] == "D"]
ok = all(scan[r]["hits"] for r in drows) and not scan["G7"]["hits"] and not scan["G14"]["hits"]
print("C6 D rows with closure tokens:", {r: bool(scan[r]["hits"]) for r in drows})
print("C6 G7/G14 tokens:", scan["G7"]["hits"], scan["G14"]["hits"])
print("CONTROL PASS" if ok else "CONTROL FAIL")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

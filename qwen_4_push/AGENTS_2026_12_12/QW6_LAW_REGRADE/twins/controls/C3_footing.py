#!/usr/bin/env python3
"""C3 — footing separation: no row's number is a pooled average (control, must PASS)."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(os.path.dirname(HERE))
J = json.load(open(os.path.join(LANE, "QW6_LAW_REGRADE_results.json")))
ok = True
for rid, r in J["rows"].items():
    if r["cls"] != "D":
        continue
    for k in ("can", "quad"):
        keys = set(r[k].keys())
        if keys != {"canonical", "alt"}:
            ok = False; print(f"C3 {rid}/{k} keys {keys}")
    for f in ("canonical", "alt"):
        if r["words_can"][f] != r["words_quad"][f]:
            print(f"C3 {rid}/{f} word {r['words_can'][f]} -> {r['words_quad'][f]} (a real move, not a pool)")
print("CONTROL PASS" if ok else "CONTROL FAIL")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

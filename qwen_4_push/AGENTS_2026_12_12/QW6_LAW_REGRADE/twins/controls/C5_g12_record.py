#!/usr/bin/env python3
"""C5 — the CAN G12 numbers reproduce the record's LFL1 7.72/7.24 and 7.01/7.24 (control, must PASS)."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(os.path.dirname(HERE))
J = json.load(open(os.path.join(LANE, "QW6_LAW_REGRADE_results.json")))
c = J["rows"]["G12"]["can"]
ok = (abs(c["canonical"]["chi2_F"] - 7.72) <= 0.01 and abs(c["canonical"]["chi2_L_best"] - 7.24) <= 0.01
      and abs(c["alt"]["chi2_F"] - 7.01) <= 0.01 and c["canonical"]["lfl_label"] == "LEVEL"
      and c["alt"]["lfl_label"] == "LEVEL")
print(f"C5 CAN LFL1 canonical {c['canonical']['chi2_F']:.3f}/{c['canonical']['chi2_L_best']:.3f} "
      f"{c['canonical']['lfl_label']}; alt {c['alt']['chi2_F']:.3f} {c['alt']['lfl_label']}")
print("CONTROL PASS" if ok else "CONTROL FAIL")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

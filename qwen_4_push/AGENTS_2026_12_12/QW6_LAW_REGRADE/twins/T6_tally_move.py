#!/usr/bin/env python3
"""T6 — move a row's word without its number: assert G12 stays PASSES under QUAD although the
scorer's label is PREDICTED HALO PREFERRED.  Must FAIL on content."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE)
J = json.load(open(os.path.join(LANE, "QW6_LAW_REGRADE_results.json")))
r = J["rows"]["G12"]
ok = r["words_quad"]["canonical"] == "PASSES" and r["quad"]["canonical"]["lfl_label"] == "LEVEL"
print(f"T6 G12 QUAD word {r['words_quad']['canonical']}, label {r['quad']['canonical']['lfl_label']} "
      f"-> {'PASSED (criteria wrong)' if ok else 'FAILS AS REQUIRED'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

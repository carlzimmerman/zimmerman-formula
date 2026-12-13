#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Merge the lane's captures into QW6_G3_PHANTOM_BRAID_results.json (information only)."""
import json
import os
import sys

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")
LANE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def load(name):
    p = os.path.join(LANE, name)
    return json.load(open(p)) if os.path.exists(p) else None


out = {"lane": "QW6_G3_PHANTOM_BRAID", "wave": "2026-12-12", "terminal_line": TERM,
       "word_Q_A": "OPEN (exact missing: correct KGB quadratic-action reduction for A and c_s^2; "
                   "and the V(theta)!=0 branch of the enumerated class: the shift-symmetric "
                   "branch's best |dw| = 0.162141 / 0.339650 > 0.02)",
       "word_Q_B": "FAIL (charge: 0.07424 / 0.05854 of Q_req at beta_tr=1; required beta 14.685 / "
                   "19.284 > 4 pi = 12.566; radiative fraction 0.2629 / 0.2691 < 0.80, converging "
                   "to ~0.31 with dtau)",
       "c_T": "PROVED (identity c_T^2 = G_T/F_T = 1; Lean module QW6PhantomBraid.lean, standard axioms)",
       "static_zeros": "G0a/G1/G3/G4/G5/G9 exact (witnesses in kgb_derive.out)",
       "derive": load("kgb_derive.json"),
       "construct": load("kgb_construct.json"),
       "collapse": load("collapse.json")}
with open(os.path.join(LANE, "QW6_G3_PHANTOM_BRAID_results.json"), "w") as fh:
    json.dump(out, fh, indent=1, sort_keys=True)
print("QW6_G3_PHANTOM_BRAID_results.json written")
print(TERM)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

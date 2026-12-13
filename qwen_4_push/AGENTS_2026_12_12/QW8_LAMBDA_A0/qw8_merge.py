#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""qw8_merge.py -- merge the Part A, Part B and twins/controls captures into
QW8_LAMBDA_A0_results.json (the lane's single results file).

Run after qw8_p1.py, qw8_p2.py and qw8_twins.sh.
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(HERE, "qw8_p1_results.json")) as f:
    p1 = json.load(f)
with open(os.path.join(HERE, "qw8_p2_results.json")) as f:
    p2 = json.load(f)

out = {
    "lane": "QW8_LAMBDA_A0",
    "pillar": 30,
    "criteria": "FROZEN_CRITERIA.md (a8ac14e752, committed alone first)",
    "termination_line": ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; "
                         "footings never pooled; adopts nothing; changes no gate word."),
    "partA": {
        "checks": p1["checks"],
        "numbers": p1["numbers"],
        "fails": p1["fails"],
        "verdict": p1["verdict_partA"],
        "words": {"A-SCALING": "DERIVED (scope: the scaling, not the number)",
                  "A-COEFFICIENT": "NEGATIVE",
                  "A-VALUE": "POSTULATE"},
    },
    "partB": {
        "checks": p2["checks"],
        "numbers": p2["numbers"],
        "fails": p2["fails"],
        "verdict": p2["verdict_partB"],
        "words": {"B-SELECTED": "no", "B-BRACKETED": "yes: a2_IL > 0 gives n < (5-sqrt5)/2 = 1.38197",
                  "B-BLIND": "yes for a2_FS, c_s^2, caustics",
                  "B-NEGATIVE": "yes (Form B not unique: the eps ray)",
                  "B6": "INCONSISTENT: Part A's law is n=2 and a2_IL(n=2) < 0"},
    },
    "twins": "8/8 DETECTED (qw8_twins.out)",
    "controls": "7/7 PASS (qw8_twins.out)",
    "headline": ("NEGATIVE on both pillar-30 claims: the single-scale dS/Unruh-Verlinde action "
                 "does not force kappa = 1/2 (it forces kappa = Z = 5.7888 at a0 = 2cH_Lambda, "
                 "and selects the n=2 law, not Form B), and positivity/subluminality do not "
                 "select Form B uniquely (they bracket the capacity family to n < 1.38197 and "
                 "exclude n=2 and the standard kernel; an eps != 0 ray passes). "
                 "A-SCALING DERIVED (scope); A-VALUE POSTULATE."),
}
with open(os.path.join(HERE, "QW8_LAMBDA_A0_results.json"), "w") as f:
    json.dump(out, f, indent=1, sort_keys=True)
print("WROTE QW8_LAMBDA_A0_results.json")
print("partA fails:", p1["fails"] or "none", "| partB fails:", p2["fails"] or "none")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

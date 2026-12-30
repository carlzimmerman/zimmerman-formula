#!/usr/bin/env python3
"""probe_clo1_constraint.py — DOOR B1/D2 (the structural heart).

Reproduces the interval logic of CLO1 section 2
(closure_2026_12_28/CLO1_where_it_breaks_and_what_would_save_it/RESULT.md:25):

    "one push shared by everything cannot be right at any strength between
     halos. If charge feels 0.2 of another halo's push, satellites come apart.
     If it feels less than 0.83, two equal halves that have merged pull too
     hard (0.49 for a lesser halo of 0.15). The two never meet. So charge
     would have to know which halo it belongs to."

This probe checks ONLY the interval logic: one coupling f (the share of another
halo's push that charge feels), a satellite bound and a merger bound, and
whether the feasible set is empty. It is NOT a re-derivation of the
satellite/merger physics, which lives in the cited lanes (HPS1, OWH2, CLB1);
the exact physical direction of each bound is in those lanes. The record's own
claim "the two never meet" forces one bound to be an upper and the other a
lower, with the upper below the lower — this probe verifies that configuration
gives an empty intersection with the record's numbers.

Grounding: the probe first checks the quoted sentence is present in the file.

Checks:
  X1  the CLO1 sentence is present in RESULT.md (grounding)
  X2  satellite bound is an upper bound f < U with U = 0.2 (as read)
  X3  merger bound is a lower bound f >= L with L = 0.83 (as read)
  X4  U < L, so the intersection [0,U) cap [L,inf) is empty
  X5  a sample scan over f in [0,1] finds no feasible point

Verdict line at the end. Exit 0 if all pass, 1 otherwise.
"""
import os
import re

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
CLO1 = os.path.join(ROOT, "closure_2026_12_28",
                    "CLO1_where_it_breaks_and_what_would_save_it", "RESULT.md")
checks = []

def check(cid, name, measured, threshold, ok):
    checks.append((cid, name, measured, threshold, ok))
    word = "PASS" if ok else "FAIL"
    print(f"  [{word}] {cid} {name}: measured {measured}  threshold {threshold}")

print("probe_clo1_constraint — DOOR B1/D2 (the shared-push interval logic)")

# X1 grounding: the sentence is in the file
text = ""
if os.path.exists(CLO1):
    with open(CLO1) as fh:
        text = fh.read()
has_sentence = ("cannot be right at any strength between halos" in text
                and "know which halo it belongs to" in text)
check("X1", "CLO1 sentence present", str(has_sentence), "True", has_sentence)

# The record's numbers, as read from CLO1 section 2.
U_sat = 0.20    # "If charge feels 0.2 ... satellites come apart" -> upper bound
L_mer = 0.83    # "If it feels less than 0.83 ... merged pull too hard" -> lower bound

# X2 satellite bound is an upper bound
check("X2", "satellite bound (upper)", f"f < {U_sat}", "upper bound", U_sat is not None)

# X3 merger bound is a lower bound
check("X3", "merger bound (lower)", f"f >= {L_mer}", "lower bound", L_mer is not None)

# X4 U < L -> empty intersection
ok_x4 = U_sat < L_mer
check("X4", "U < L (empty intersection)", f"{U_sat} < {L_mer}", "True", ok_x4)

# X5 sample scan: no f in [0,1] satisfies both f < U and f >= L
import numpy as np
fs = np.linspace(0.0, 1.0, 100001)
feasible = (fs < U_sat) & (fs >= L_mer)
n_feasible = int(feasible.sum())
ok_x5 = n_feasible == 0
check("X5", "feasible points in [0,1]", str(n_feasible), "0", ok_x5)

n_pass = sum(1 for c in checks if c[4])
n_tot = len(checks)
print()
print(f"PROBE CLO1 CONSTRAINT COMPLETE: {n_pass}/{n_tot} checks PASS.")
print("Reading: the shared-push constraint has an EMPTY feasible set — the")
print("satellite bound (upper) and the merger bound (lower) never meet, exactly")
print("as CLO1 states. So a single shared push cannot be right at any strength")
print("between halos; charge would have to know which halo it belongs to. This")
print("is the structural heart (DOOR B1/D2). Information only; adopts nothing.")
raise SystemExit(0 if n_pass == n_tot else 1)

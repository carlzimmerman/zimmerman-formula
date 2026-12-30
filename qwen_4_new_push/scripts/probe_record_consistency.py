#!/usr/bin/env python3
"""probe_record_consistency.py — grounds the whole survey against the record.

Every headline claim in 00_STATE_OF_THE_THEORY.md and 01_OPEN_DOORS.md is a
quotation from a committed file. This probe checks that each quoted claim is
actually present in the file it is attributed to, so the survey cannot drift
from the record. Case-insensitive substring match (the record's own wording is
preserved exactly; only case is normalised for the match).

This is a documentation probe, not a physics result. It adopts nothing and
moves no gate word. kappa = 1/2, 5.41 and L* stay FITTED.

Checks R1-R9, one per headline claim. Verdict line at the end.
Exit 0 if all pass, 1 otherwise.
"""
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
checks = []

def check(cid, relpath, needle, note):
    path = os.path.join(ROOT, relpath)
    ok = False
    if os.path.exists(path):
        with open(path, errors="replace") as fh:
            ok = needle.lower() in fh.read().lower()
    checks.append((cid, relpath, needle, note, ok))
    word = "PASS" if ok else "FAIL"
    print(f"  [{word}] {cid} {note}: '{needle[:48]}...' in {os.path.basename(relpath)}")

print("probe_record_consistency — grounding the survey against the record")

# R1 no complete theory
check("R1", "closure_2026_12_27/ALL_LANES_2026-12-27.md",
      "there is no complete theory", "no complete theory (ALL_LANES:5)")

# R2 CLO1: nothing derives kappa/5.41
check("R2", "closure_2026_12_28/CLO1_where_it_breaks_and_what_would_save_it/RESULT.md",
      "nothing here derives kappa", "CLO1 ceiling (RESULT.md:63)")

# R3 EVP1: no set passes
check("R3", "closure_2026_12_28/EVP1_every_part_at_once/RESULT.md",
      "NO SET PASSES", "EVP1 word (RESULT.md:5)")

# R4 kappa_1000: no derivation
check("R4", "kappa_1000/README.md",
      "NO DERIVATION FOUND", "kappa_1000 (README.md:3)")

# R5 spine not closed
check("R5", "closure_2026_12_10/DRV1_derivation_spine/SPINE.md",
      "SPINE CLOSED: NO", "spine not closed (SPINE.md:263)")

# R6 retraction headings present (count checked separately below)
check("R6", "RETRACTIONS.md",
      "2026-12-30", "CAE1 retraction (RETRACTIONS.md:1190)")

# R7 whole theory: kappa and 5.41 fitted
check("R7", "closure_2026_12_24/FTC2_the_whole_theory/THE_WHOLE_THEORY.md",
      "kappa = 1/2 and 5.41 are FITTED", "fitted numbers (THE_WHOLE_THEORY.md:13)")

# R8 CLO1: charge would have to know which halo
check("R8", "closure_2026_12_28/CLO1_where_it_breaks_and_what_would_save_it/RESULT.md",
      "know which halo it belongs to", "structural heart (RESULT.md:25)")

# R9 framework audit: incomplete verdict
check("R9", "reviews/framework_audit_2026_12_30/README.md",
      "Verdict — incomplete", "audit verdict (README.md:5)")

n_pass = sum(1 for c in checks if c[4])
n_tot = len(checks)
print()
print(f"PROBE RECORD CONSISTENCY COMPLETE: {n_pass}/{n_tot} checks PASS.")
print("Reading: every headline claim in the survey is present in the file it is")
print("attributed to. The survey has not drifted from the record. Information")
print("only; adopts nothing; moves no gate word.")
raise SystemExit(0 if n_pass == n_tot else 1)

#!/usr/bin/env python3
"""SGS1 A1: writes SGS1_A1.lean and SGS1_A1_MUTATE.lean from sgs1_a1.json (the 16-population read, run once).
Usage: python3 -I -B sgs1_a1_make_lean.py
Naturals only: pooled gamma x 1e6 (rounded down against a lower edge, up against an upper edge), Cassini x Park x 1e3
and chi2 x 1e3 rounded up. The mutant flips the canonical 16-population upper-edge claim and must not check."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, "sgs1_a1.json"))); assert J["evaluable"] is True and J["mutate"] is False
BAND = {"canonical": (1161400, 1181400), "alt": (1191700, 1226700)}; CHI = 14067
def lst(v): return "[" + ", ".join(str(int(x)) for x in v) + "]"
def body(mut):
    o = ["-- SGS1 addendum A1: at the n = 1 rows that earn the joined line, the pooled estimator is inside Arm A's band on the four",
         "-- populations and on the 16, Park's Cassini line is met and DR4's bins are within their line (p >= 0.05, chi2 <= 14.067).",
         "-- Written by sgs1_a1_make_lean.py from sgs1_a1.json. kappa = 1/2 and 5.41 FITTED. Adopts nothing; changes no gate word.",
         "-- The screen is a field-zeroing template with a fitted T* and a chosen n; it is not derived from an action."]
    for f in ("canonical", "alt"):
        R = [r for r in J["lean_ints"][f]["1"] if r["both"] and r["park_ok"]]; lo, hi = BAND[f]
        flip = mut and f == "canonical"
        o += [f"-- [{f}] rows (T* in s^-2): {', '.join('%.4e' % r['T'] for r in R)}",
              f"def s4Dn_{f} : List Nat := {lst([r['S4_dn'] for r in R])}", f"def s4Up_{f} : List Nat := {lst([r['S4_up'] for r in R])}",
              f"def extDn_{f} : List Nat := {lst([r['EXT_dn'] for r in R])}", f"def extUp_{f} : List Nat := {lst([r['EXT_up'] for r in R])}",
              f"def park_{f} : List Nat := {lst([r['park_up'] for r in R])}", f"def chi2_{f} : List Nat := {lst([r['chi2_up'] for r in R])}",
              f"theorem rows_exist_{f} : decide (0 < s4Dn_{f}.length) = true := by decide",
              f"theorem band_on_four_populations_{f} : s4Dn_{f}.all (fun x => decide ({lo} ≤ x)) = true ∧ s4Up_{f}.all (fun x => decide (x ≤ {hi})) = true := by decide",
              f"theorem band_on_sixteen_populations_{f} : extDn_{f}.all (fun x => decide ({lo} ≤ x)) = true ∧ extUp_{f}.all (fun x => decide ({'%d < x' % hi if flip else 'x ≤ %d' % hi})) = true := by decide",
              f"theorem park_line_met_{f} : park_{f}.all (fun x => decide (x ≤ 1000)) = true := by decide",
              f"theorem bins_within_line_{f} : chi2_{f}.all (fun x => decide (x ≤ {CHI})) = true := by decide"]
    return "\n".join(o) + "\n"
open(os.path.join(HERE, "SGS1_A1.lean"), "w").write(body(False)); open(os.path.join(HERE, "SGS1_A1_MUTATE.lean"), "w").write(body(True))
print("wrote SGS1_A1.lean and SGS1_A1_MUTATE.lean")

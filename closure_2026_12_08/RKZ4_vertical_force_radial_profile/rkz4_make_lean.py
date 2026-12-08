#!/usr/bin/env python3
"""RKZ4: writes RKZ4.lean and RKZ4_MUTATE.lean from rkz4_stage2.json (chi-squared x 100, rounded; the line rounded up).

  python3 -I -B rkz4_make_lean.py
"""
import json, math, os
from scipy.stats import chi2
HERE = os.path.dirname(os.path.abspath(__file__))
s2 = json.load(open(os.path.join(HERE, "rkz4_stage2.json")))
I = lambda x: int(round(100 * x))
keys = ["E1|canonical", "E1|alt", "E2|canonical", "E2|alt"]
reads = list(s2[keys[0]]["grade"]["best"].keys())
line = chi2.isf(0.0027, s2[keys[0]]["grade"]["N"])
col = lambda x: "[" + ", ".join(str(I(s2[k]["grade"]["best"][x][1])) for k in keys) + "]"
halo = "[" + ", ".join(str(I(s2[k]["grade"]["best_H"][1])) for k in keys) + "]"
newt = "[" + ", ".join(str(I(min(s2[k]["grade"]["chi2"]["N"].values()))) for k in keys) + "]"
hmin = "[" + ", ".join(str(I(min(q["h"] for x in ["N"] + reads for q in s2[k]["shape"][x].values()))) for k in keys) + "]"
hdat = "[" + ", ".join(str(I(s2[k]["data_fit"][2] + 3 * s2[k]["data_fit"][3])) for k in keys) + "]"
body = f"""-- RKZ4: the lane's words from its integer tables (chi-squared x 100, written by rkz4_make_lean.py from rkz4_stage2.json).
-- Order of every list: [E1 canonical, E1 alt, E2 canonical, E2 alt]. E1 = the table's errors, E2 = with 5 % added.
-- A curve is excluded (p < 0.0027 at 43 rows) iff its chi-squared exceeds the line {line:.4f} (scipy chi2.isf).
-- kappa = 1/2 FITTED. Adopts nothing.
def line : Int := {math.ceil(100 * line)}
def dLine : Int := 900
-- smallest chi-squared over the nine census variants, per reading; the halo's over nine variants x four masses
def cRMv : List Int := {col("RMv")}
def cRMphi : List Int := {col("RMphi")}
def cEF : List Int := {col("EF")}
def cHalo : List Int := {halo}
def cNewton : List Int := {newt}

def excl (c : Int) : Bool := decide (c ≥ line)
-- decision 2026-11-24b's vector rule: EXCLUDED (vertical) iff all three readings are excluded
def w1 (i : Nat) : Bool := excl (cRMv.getD i 0) && excl (cRMphi.getD i 0) && excl (cEF.getD i 0)
theorem w1_canonical_no_verdict : (w1 0 || w1 2) = false := by decide
theorem w1_alt_excluded_at_table_errors : w1 1 = true := by decide
theorem w1_alt_no_verdict_with_five_percent : w1 3 = false := by decide
-- the round readings: RM-phi excluded everywhere; RM-v excluded except alt at E2
theorem rmphi_excluded_everywhere : cRMphi.all excl = true := by decide
theorem rmv_excluded_except_alt_E2 : (excl (cRMv.getD 0 0) && excl (cRMv.getD 1 0) && excl (cRMv.getD 2 0) && !excl (cRMv.getD 3 0)) = true := by decide
-- the exact field: excluded only on alt at the table's errors
theorem exact_field_excluded_only_alt_E1 : (!excl (cEF.getD 0 0) && excl (cEF.getD 1 0) && !excl (cEF.getD 2 0) && !excl (cEF.getD 3 0)) = true := by decide
theorem halo_never_excluded : cHalo.all (fun c => !excl c) = true := by decide
theorem newton_always_excluded : cNewton.all excl = true := by decide
-- LFL1's vector rule with F = the exact field (the smallest of the three in all four cases)
theorem exact_field_is_F : (List.range 4).all (fun i => decide (cEF.getD i 0 ≤ cRMv.getD i 0) && decide (cEF.getD i 0 ≤ cRMphi.getD i 0)) = true := by decide
def delta (i : Nat) : Int := cHalo.getD i 0 - cEF.getD i 0
theorem w2_halo_preferred_only_alt_E1 : (decide (delta 1 ≤ -dLine) && decide (delta 0 > -dLine) && decide (delta 2 > -dLine) && decide (delta 3 > -dLine)
    && decide (delta 0 < dLine) && decide (delta 2 < dLine) && decide (delta 3 < dLine)) = true := by decide
-- shape (information): the shortest model scale length (x 100 kpc) exceeds the rows' own plus three of its errors
def hShortest : List Int := {hmin}
def hRowsPlus3 : List Int := {hdat}
theorem every_model_slope_too_long : (List.range 4).all (fun i => decide (hShortest.getD i 0 > hRowsPlus3.getD i 0)) = true := by decide
"""
open(os.path.join(HERE, "RKZ4.lean"), "w").write(body)
open(os.path.join(HERE, "RKZ4_MUTATE.lean"), "w").write(body + "\n-- PLANTED FALSE: the bracket excluded on the canonical footing at the table's errors. Must not compile.\ntheorem planted_canonical_excluded : w1 0 = true := by decide\n")
print("line", line, "| RMv", col("RMv"), "RMphi", col("RMphi"), "EF", col("EF"), "halo", halo, "Newton", newt, "hmin", hmin, "hdat+3", hdat)

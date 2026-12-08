#!/usr/bin/env python3
"""RKZ5: writes RKZ5.lean and RKZ5_MUTATE.lean from rkz5_stage2.json (chi-squared x 100 and z x 100, rounded; the fit
line rounded up).

  python3 -I -B rkz5_make_lean.py
"""
import json, math, os
from scipy.stats import chi2
HERE = os.path.dirname(os.path.abspath(__file__))
s2 = json.load(open(os.path.join(HERE, "rkz5_stage2.json")))
I = lambda x: int(round(100 * x))
keys = [f"{e}|{f}|{b}" for e in ("E1", "E2") for f in ("canonical", "alt") for b in ("V", "Li")]
assert all(k in s2 for k in keys) and all(s2[k]["q"][x]["status"] == "ok" for k in keys for x in s2[k]["q"])
line = chi2.isf(0.0027, 42)
c = lambda x: "[" + ", ".join(str(I(s2[k]["q"][x]["chi2min"])) for k in keys) + "]"
z = lambda x: "[" + ", ".join(str(I(s2[k]["q"][x]["z"])) for k in keys) + "]"
body = f"""-- RKZ5: the lane's words from its integer tables (written by rkz5_make_lean.py from rkz5_stage2.json).
-- Order of every list: [E1 canonical V, E1 canonical Li, E1 alt V, E1 alt Li, E2 canonical V, E2 canonical Li, E2 alt V, E2 alt Li].
-- E1 = the table's errors, E2 = with 5 % added; V / Li = the two bulges. c* = smallest chi-squared on the R_d grid x 100;
-- z* = (R_d - 2.64)/sqrt(error^2 + 0.13^2) x 100. A curve fits (p >= 0.0027 at 42 degrees of freedom) iff its
-- chi-squared is at most {line:.4f} (scipy chi2.isf). kappa = 1/2 FITTED. Adopts nothing.
def line : Int := {math.ceil(100 * line)}
def cRMv : List Int := {c("RMv")}
def cRMphi : List Int := {c("RMphi")}
def cEF : List Int := {c("EF")}
def cNewton : List Int := {c("N")}
def cHalo : List Int := {c("H")}
def zRMv : List Int := {z("RMv")}
def zRMphi : List Int := {z("RMphi")}
def zEF : List Int := {z("EF")}
def zNewton : List Int := {z("N")}
def zHalo : List Int := {z("H")}

def fits (c : Int) : Bool := decide (c < line)
def cons (z : Int) : Bool := decide (-200 ≤ z) && decide (z ≤ 200)
def incons (z : Int) : Bool := decide (z ≤ -300) || decide (300 ≤ z)
-- V1 and V2, the round readings: they fit in all eight cases and their R_d is inconsistent with star counts in all eight
theorem round_readings_fit_everywhere : (cRMv.all fits && cRMphi.all fits) = true := by decide
theorem round_readings_inconsistent_with_star_counts_everywhere : (zRMv.all incons && zRMphi.all incons) = true := by decide
theorem round_readings_below_star_counts : (zRMv.all (fun z => decide (z < 0)) && zRMphi.all (fun z => decide (z < 0))) = true := by decide
-- V1 and V2, the exact field: consistent with star counts in all eight; fits only on canonical (bulge Li at E1, both bulges at E2)
theorem exact_field_consistent_everywhere : zEF.all cons = true := by decide
theorem exact_field_fits_only_canonical_Li_E1_and_canonical_E2 :
    ((List.range 8).map (fun i => fits (cEF.getD i 0))) = [false, true, false, false, true, true, false, false] := by decide
-- V3: ROUND SEPARATED iff the lower of RM-v and RM-phi is lower than the exact field's by 9 or more
def roundSep (i : Nat) : Bool := decide (min (cRMv.getD i 0) (cRMphi.getD i 0) + 900 ≤ cEF.getD i 0)
def discSep (i : Nat) : Bool := decide (cEF.getD i 0 + 900 ≤ cRMv.getD i 0) && decide (cEF.getD i 0 + 900 ≤ cRMphi.getD i 0)
theorem v3_round_separated_everywhere : (List.range 8).all roundSep = true := by decide
theorem v3_never_disc_hugging_separated : (List.range 8).all (fun i => !discSep i) = true := by decide
-- no reading both fits and is inside the star counts' 2 sigma except the exact field where it fits
theorem no_round_reading_fits_and_is_consistent :
    (List.range 8).all (fun i => !(fits (cRMv.getD i 0) && cons (zRMv.getD i 0)) && !(fits (cRMphi.getD i 0) && cons (zRMphi.getD i 0))) = true := by decide
-- information: Newton on the baryons alone and the predicted halo fit in all eight cases, both below star counts
theorem newton_fits_everywhere_and_is_inconsistent : (cNewton.all fits && zNewton.all incons) = true := by decide
theorem halo_fits_everywhere : cHalo.all fits = true := by decide
theorem halo_never_consistent_with_star_counts : zHalo.all (fun z => !cons z) = true := by decide
theorem halo_inconsistent_except_bulge_V_at_E2 :
    ((List.range 8).map (fun i => incons (zHalo.getD i 0))) = [true, true, true, true, false, true, false, true] := by decide
"""
open(os.path.join(HERE, "RKZ5.lean"), "w").write(body)
open(os.path.join(HERE, "RKZ5_MUTATE.lean"), "w").write(body + "\n-- PLANTED FALSE: RM-v's scale length inside the star counts' 2 sigma on canonical, bulge V, table errors. Must not compile.\ntheorem planted_rmv_consistent : cons (zRMv.getD 0 0) = true := by decide\n")
print("line", line, "| c RMv", c("RMv"), "RMphi", c("RMphi"), "EF", c("EF"), "N", c("N"), "H", c("H"))
print("z RMv", z("RMv"), "RMphi", z("RMphi"), "EF", z("EF"), "N", z("N"), "H", z("H"))

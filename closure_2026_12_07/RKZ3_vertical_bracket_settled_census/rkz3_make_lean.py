#!/usr/bin/env python3
"""RKZ3: writes RKZ3.lean and RKZ3_MUTATE.lean from rkz3_stage2.json (integers = value x 100, rounded).

  python3 -I rkz3_make_lean.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
s2 = json.load(open(os.path.join(HERE, "rkz3_stage2.json")))
I = lambda x: int(round(100 * x))
L = lambda xs: "[" + ", ".join(str(I(x)) for x in xs) + "]"
keys = [f"{m}|{f}" for m in ("P", "Pa") for f in ("canonical", "alt")]          # graded: P can, P alt, Pa can, Pa alt
info = [f"{m}|{f}" for m in ("I68", "KZD1") for f in ("canonical", "alt")]
col = lambda ks, k: [s2[x]["d_bracket"] if k == "B" else s2[x]["d"][k] for x in ks]
body = f"""-- RKZ3: the lane's words from its integer tables (sigma x 100, written by rkz3_make_lean.py from rkz3_stage2.json).
-- Order of the graded lists: [P canonical, P alt, Pa canonical, Pa alt]; P = 66.4 +- 2.2, Pa = 67.55 +- 2.04.
-- kappa = 1/2 FITTED. Adopts nothing.
def line3 : Int := 300
def line2 : Int := 200
def dBracket : List Int := {L(col(keys, "B"))}
def dRMv : List Int := {L(col(keys, "RMv"))}
def dRMphi : List Int := {L(col(keys, "RMphi"))}
def dEF : List Int := {L(col(keys, "EF"))}
def dHalo : List Int := {L(col(keys, "H"))}
-- information rows (I68 = 68 +- 4, KZD1 = 72.00 +- 14.10; canonical, alt each): bracket and exact field
def dBracketInfo : List Int := {L(col(info, "B"))}
def dEFInfo : List Int := {L(col(info, "EF"))}

def excluded (d : Int) : Bool := decide (d ≥ line3)
def haloPreferred (dF dH : Int) : Bool := decide (dH ≤ line2) && decide (dF ≥ line3)

theorem bracket_not_excluded_P_and_Pa : dBracket.all (fun d => !excluded d) = true := by decide
theorem rmv_alone_not_excluded : dRMv.all (fun d => !excluded d) = true := by decide
theorem rmphi_alone_not_excluded : dRMphi.all (fun d => !excluded d) = true := by decide
theorem exact_field_alone_canonical_not_excluded : (excluded (dEF.getD 0 0) || excluded (dEF.getD 2 0)) = false := by decide
theorem exact_field_alone_alt_excluded : (excluded (dEF.getD 1 0) && excluded (dEF.getD 3 0)) = true := by decide
theorem exact_field_alone_alt_halo_preferred : (haloPreferred (dEF.getD 1 0) (dHalo.getD 1 0) && haloPreferred (dEF.getD 3 0) (dHalo.getD 3 0)) = true := by decide
-- no word differs between P and Pa (the lane's "DEPENDS ON THE ERROR ADOPTED" flag is not raised)
theorem words_same_P_and_Pa :
    (excluded (dBracket.getD 0 0) == excluded (dBracket.getD 2 0)) && (excluded (dBracket.getD 1 0) == excluded (dBracket.getD 3 0))
    && (excluded (dEF.getD 0 0) == excluded (dEF.getD 2 0)) && (excluded (dEF.getD 1 0) == excluded (dEF.getD 3 0)) = true := by decide
theorem information_rows_exclude_nothing : (dBracketInfo ++ dEFInfo).all (fun d => !excluded d) = true := by decide
"""
open(os.path.join(HERE, "RKZ3.lean"), "w").write(body)
open(os.path.join(HERE, "RKZ3_MUTATE.lean"), "w").write(body + "\n-- PLANTED FALSE: the bracket excluded at P on the canonical footing. Must not compile.\ntheorem planted_bracket_excluded : excluded (dBracket.getD 0 0) = true := by decide\n")
print("written: RKZ3.lean, RKZ3_MUTATE.lean"); print("dBracket", L(col(keys, "B")), "dRMv", L(col(keys, "RMv")), "dRMphi", L(col(keys, "RMphi")), "dEF", L(col(keys, "EF")), "dHalo", L(col(keys, "H")))

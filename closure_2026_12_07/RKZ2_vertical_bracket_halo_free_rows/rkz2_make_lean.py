#!/usr/bin/env python3
"""RKZ2: writes RKZ2.lean and RKZ2_MUTATE.lean from the lane's own JSON outputs (integers = value x 100, rounded).

  python3 -I rkz2_make_lean.py <repo root>
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
s2 = json.load(open(os.path.join(HERE, "rkz2_stage2.json"))); pu = json.load(open(os.path.join(HERE, "rkz2_pulsars.json")))
I = lambda x: int(round(100 * x))
L = lambda xs: "[" + ", ".join(str(I(x)) for x in xs) + "]"
foot = ("canonical", "alt")
dB = [s2[f"P|{f}"]["d_bracket"] for f in foot]; dR = [s2[f"P|{f}"]["d_RMv"] for f in foot]
dE = [s2[f"P|{f}"]["d_EF"] for f in foot]; dH = [s2[f"P|{f}"]["d_H"] for f in foot]
kz = [s2[f"{m}|{f}"][k] for m in ("M1", "M2") for f in foot for k in ("d_bracket", "d_RMv", "d_EF", "d_H")]
sh = [v["S_halo"][1] for v in pu.values()]; se = [v["S_EF"] for v in pu.values()]
lr = [abs(v["line"]["exact field"][0]) / v["line"]["exact field"][1] for v in pu.values()]           # sigma from RM-v
le = [abs(1 - v["line"]["exact field"][0]) / v["line"]["exact field"][1] for v in pu.values()]       # sigma from the exact field
body = f"""-- RKZ2: the lane's words from its integer tables (value x 100, written by rkz2_make_lean.py from the JSON outputs).
-- kappa = 1/2 FITTED. Adopts nothing.
def line3 : Int := 300
def line2 : Int := 200
-- published K_z(1.1 kpc) 66.4 +- 2.2: distances in sigma x 100, [canonical, alt]
def dBracket : List Int := {L(dB)}
def dRMv : List Int := {L(dR)}
def dEF : List Int := {L(dE)}
def dHalo : List Int := {L(dH)}
-- KZD1's DR4 values at 1.1 and 2.0 kpc: every distance (bracket, RM-v, exact field, halo; both footings)
def dKZD1 : List Int := {L(kz)}
-- pulsars (post-result information): largest S between RM-v and the halo, S between RM-v and the exact field,
-- and sigma from RM-v / from the exact field on the line between them; 16 cases (2 compilations x 2 footings x 4 rows)
def sHalo : List Int := {L(sh)}
def sEF : List Int := {L(se)}
def fromRMv : List Int := {L(lr)}
def fromEF : List Int := {L(le)}

def excluded (d : Int) : Bool := decide (d ≥ line3)
def haloPreferred (dF dH : Int) : Bool := decide (dH ≤ line2) && decide (dF ≥ line3)

theorem bracket_not_excluded : dBracket.all (fun d => !excluded d) = true := by decide
theorem rmv_alone_not_excluded : dRMv.all (fun d => !excluded d) = true := by decide
theorem exact_field_alone_canonical_not_excluded : excluded (dEF.getD 0 0) = false := by decide
theorem exact_field_alone_alt_excluded : excluded (dEF.getD 1 0) = true := by decide
theorem exact_field_alone_alt_halo_preferred : haloPreferred (dEF.getD 1 0) (dHalo.getD 1 0) = true := by decide
theorem kzd1_excludes_nothing : dKZD1.all (fun d => !excluded d) = true := by decide
theorem pulsars_cannot_split_rmv_from_halo : sHalo.all (fun s => decide (s < line2)) = true := by decide
theorem pulsars_rmv_within_three_sigma : fromRMv.all (fun s => decide (s < line3)) = true := by decide
"""
open(os.path.join(HERE, "RKZ2.lean"), "w").write(body)
open(os.path.join(HERE, "RKZ2_MUTATE.lean"), "w").write(body + "\n-- PLANTED FALSE: the bracket excluded on the canonical footing. Must not compile.\ntheorem planted_bracket_excluded : excluded (dBracket.getD 0 0) = true := by decide\n")
print("written: RKZ2.lean, RKZ2_MUTATE.lean"); print(f"dEF {L(dE)} sHalo max {max(I(x) for x in sh)} fromRMv max {max(I(x) for x in lr)} fromEF min {min(I(x) for x in le)} max {max(I(x) for x in le)} sEF {min(I(x) for x in se)}-{max(I(x) for x in se)}")

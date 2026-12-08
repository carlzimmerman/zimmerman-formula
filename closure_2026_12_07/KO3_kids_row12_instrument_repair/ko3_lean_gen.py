#!/usr/bin/env python3
"""KO3 Lean generator (FROZEN_CRITERIA.md section 10): writes KO3.lean from ko3_fit_<columns>.json and the KA outputs, and
KO3_MUTATE.lean with every word flipped (must fail to compile).  Each d is certified from conservatively rounded printed
numbers: d_B > 2 as (R_data_down - R_pred_up) > 0 and (R_data_down - R_pred_up)^2 > 4 s_tot_up^2; |d| <= 2 as
(R_data - R_pred)^2 <= 4 s_tot_down^2 with the numerator rounded away from zero.  Adopts nothing.
  python3 -I -B ko3_lean_gen.py graded_r1"""
import os, sys, json, math
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__)); COLS = sys.argv[1]   # e.g. graded_r2_A1_A2 (post hoc A2 readings)
J = json.load(open(os.path.join(HERE, f"ko3_fit_{COLS}.json")))
def dn(x): return Fraction(math.floor(x * 1e5), 100000)
def up(x): return Fraction(math.ceil(x * 1e5), 100000)
def q(fr): return f"({fr.numerator} / {fr.denominator} : ℚ)"
def stmt(Rd, Rp, st, w, flip=False):
    if flip: w = "PASSES" if w.startswith("FAILS") else "FAILS (data above)"
    if w == "FAILS (data above)":
        num = dn(Rd) - up(Rp); return f"0 < {q(num)} ∧ 4 * {q(up(st))} ^ 2 < {q(num)} ^ 2"
    if w == "FAILS (data below)":
        num = up(Rd) - dn(Rp); return f"{q(num)} < 0 ∧ 4 * {q(up(st))} ^ 2 < {q(num)} ^ 2"
    num = max(abs(up(Rd) - dn(Rp)), abs(dn(Rd) - up(Rp))); return f"{q(num)} ^ 2 ≤ 4 * {q(dn(st))} ^ 2"
def build(flip):
    L = ["/-", f"KO3 certificate{' (MUTATE: every word flipped, must FAIL)' if flip else ''}. Folder closure_2026_12_07/KO3_kids_row12_instrument_repair.",
         "Word rule |d| <= 2 PASSES, d > 2 FAILS (data above); like for like Delta = d_B^2 - d_L^2 at +-4; Sidak line 3.745.",
         "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.", "-/", "import Mathlib", ""]
    L.append("theorem sidak_line : (1 : ℝ) - (1 - 0.00018) ^ 15 < 0.0027 := by norm_num")
    n = 0
    for f, F in J["foot"].items():
        if "words" not in F: continue
        mp = max(v["max_pull"] for v in F["KA-R3"].values())
        L.append(f"theorem kar3_{f} : {q(up(mp))} ≤ (3745 / 1000 : ℚ) := by norm_num")
        for tn, W in F["words"].items():
            for dz in ("primary", "B1"):
                r = W["rows"][dz]
                for who, Rp, w in (("B", r["R_B"], r["word_B"]), ("L", r["R_L"], r["word_L"])):
                    n += 1
                    L.append(f"theorem d{who}_{f}_{tn}_{dz} : {stmt(r['R_data'], Rp, r['s_tot'], w, flip)} := by norm_num")
            r = W["rows"]["primary"]; dl = W["like_for_like"]
            if dl.startswith("NOT EVALUABLE"): dl = dl.split("information: ")[1]
            dl = dl.split(" (")[0].rstrip(")")
            dB, dL = abs(r["R_data"] - r["R_B"]), abs(r["R_data"] - r["R_L"]); st = r["s_tot"]
            # Delta * s_tot^2 = dB^2 - dL^2 (same s_tot): certify the sign / size against 4 s_tot^2 with rounding
            if flip: dl = {"LEVEL": "FORM B CLOSER", "FORM B CLOSER": "LCDM CLOSER", "LCDM CLOSER": "LEVEL"}[dl]
            if dl == "LEVEL":
                hi = max(up(dB) ** 2 - dn(dL) ** 2, up(dL) ** 2 - dn(dB) ** 2)
                L.append(f"theorem lfl_{f}_{tn} : {q(hi)} < 4 * {q(dn(st))} ^ 2 := by norm_num")
            elif dl == "FORM B CLOSER":
                L.append(f"theorem lfl_{f}_{tn} : {q(up(dB))} ^ 2 - {q(dn(dL))} ^ 2 ≤ -4 * {q(up(st))} ^ 2 := by norm_num")
            else:
                L.append(f"theorem lfl_{f}_{tn} : {q(dn(dB))} ^ 2 - {q(up(dL))} ^ 2 ≥ 4 * {q(up(st))} ^ 2 := by norm_num")
    return "\n".join(L) + "\n", n
for flip, nm in ((False, "KO3.lean"), (True, "KO3_MUTATE.lean")):
    s, n = build(flip); open(os.path.join(HERE, nm), "w").write(s); print(nm, n, "d statements")

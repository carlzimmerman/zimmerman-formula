#!/usr/bin/env python3
"""FXG11: writes FXG11.lean (FXG11_core.lean + the printed numbers -> words) and FXG11_MUTATE.lean (one flag flipped).
    python3 -I -B fxg11_make_lean.py"""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, "fxg11.json"))); core = open(os.path.join(HERE, "FXG11_core.lean")).read()
LINE = 73683                       # chi2 line in milli-units, ceil(1000 * isf(0.01, 48)) = ceil(73682.6)
mi = lambda x: int(math.floor(1000 * x))
def words(mut=False):
    s = ["", "namespace FXG11W", "-- Word codes. Arm (a): 0 CLASS CLOSED, 1 PASSES BREAKS, 2 ROUTE FOUND. Arm (b1): 0 NO c_F, 1 OUTSIDE, 2 DATA ROUTE.",
         "-- Arm (c2): 0 DOES NOT PASS, 1 PASSES BREAKS G11c, 2 ROUTE FOUND. Numbers are chi2 x 1000 (floor) from fxg11.json.",
         "def wordA (chi2min : Nat) (passes keeps : Bool) : Nat := if passes then (if keeps then 2 else 1) else (if LINE_ < chi2min then 0 else 0)",
         f"def LINE_ : Nat := {LINE}".replace("LINE_", "LINE_")]
    s = [x for x in s[:4]] + [f"def LINE_ : Nat := {LINE}",
         "def wordA (chi2min : Nat) (passes keeps : Bool) : Nat := if passes then (if keeps then 2 else 1) else 0",
         "def wordB (npass : Nat) (inBracket : Bool) : Nat := if npass = 0 then 0 else (if inBracket then 2 else 1)",
         "def wordC (passes keeps : List Bool) : Nat := if (passes.zip keeps).any (fun p => p.1 && p.2) then 2 else if passes.any id then 1 else 0"]
    for f in ("canonical", "alt"):
        A = R["arm_a"][f]["A(0.2958) primary"]; c2 = mi(A["chi2_class_min"]); ps = bool(A["regrade"]["row_pass"]) or bool(A.get("group_search", {}).get("regrade", {}).get("row_pass", False))
        if mut and f == "canonical": ps = True
        s += [f"-- arm (a) {f}: class minimum chi2 {A['chi2_class_min']:.4f} on the frozen class A(0.2958)",
              f"theorem a_min_above_line_{f} : LINE_ < {c2} := by decide",
              f"theorem a_word_{f} : wordA {c2} {str(ps).lower()} false = 0 := by decide"]
        B = R["arm_b"][f]; npass = 0 if B["word"] == "NO c_F" else 1
        s += [f"-- arm (b1) {f}: no c_F in [0, 0.5] passes; chi2 minimum {B['chi2_min']:.4f} at c_F {B['cF_at_min']}",
              f"theorem b_min_above_line_{f} : LINE_ < {mi(B['chi2_min'])} := by decide",
              f"theorem b_word_{f} : wordB {npass} false = 0 := by decide"]
        C = R["arm_c"][f]; keys = [k for k in C if k.startswith("yc=")]
        pl = ["true" if "first_pass_eps" in C[k] else "false" for k in keys]; kl = ["true" if C[k].get("G11c_first_pass", {}).get("keeps") else "false" for k in keys]
        s += [f"-- arm (c2) {f}: least-squares chi2 per y_c " + ", ".join(f"{k} {C[k]['at_eps_ls']['chi2']:.3f}" for k in keys)]
        for k in keys: s.append(f"theorem c_ls_above_line_{f}_{k.replace('=', '_').replace('-', 'm').replace('+', 'p')} : LINE_ < {mi(C[k]['at_eps_ls']['chi2'])} := by decide")
        s.append(f"theorem c_word_{f} : wordC [{', '.join(pl)}] [{', '.join(kl)}] = 0 := by decide")
    A1 = json.load(open(os.path.join(HERE, "fxg11_a1.json")))["A1"]
    s += ["-- A1 V1: own-profile ESD / point-mass ESD of (1 + X) M_b, x 1e5 (floor of max, ceil-safe floor of min at R >= 1.2 r_ta)"]
    for f in ("canonical", "alt"):
        for i, b in enumerate(A1[f"V1|{f}"]["per_bin"]):
            r = b["ratio_1pX"]; mx = int(math.ceil(1e5 * max(r))); far = r[-b["n_far"]:]; mn = int(math.floor(1e5 * min(far)))
            s.append(f"theorem v1_{f}_bin{i + 1} : {mx} ≤ 100100 ∧ 99900 ≤ {mn} := by decide")
        q = A1[f"V2|{f}"]["q >= 0"]; sl = int(round(1000 * q["slope"])); v3 = A1[f"V3|{f}"]["(i) Mph(x_ta)/X"]; s3 = int(round(1e4 * v3["slope"]))
        s.append(f"-- A1 V2/V3 {f}: q per bin {[round(x, 3) for x in q['q']]}, demand slope {q['slope']:+.3f}; Mph(x_ta)/X slope {v3['slope']:+.4f}")
        s.append(f"theorem v3_same_sign_{f} : ({sl} : Int) < 0 ∧ ({s3} : Int) < 0 := by decide")
    s += ["end FXG11W", "", "#print axioms FXG11.esd_le_point", "#print axioms FXG11.esd_eq_point_iff",
          "#print axioms FXG11.beta_bounds", "#print axioms FXG11.esd_offset_free", "#print axioms FXG11.layout_law_local",
          "#print axioms FXG11.layout_total", "#print axioms FXG11W.a_word_canonical", "#print axioms FXG11W.c_word_alt", ""]
    return "\n".join(s)
open(os.path.join(HERE, "FXG11.lean"), "w").write(core + words(False))
open(os.path.join(HERE, "FXG11_MUTATE.lean"), "w").write(core + words(True).replace("namespace FXG11W", "-- MUTATE: arm (a) canonical pass flag flipped to true; a_word_canonical must fail\nnamespace FXG11W"))
print("wrote FXG11.lean, FXG11_MUTATE.lean")

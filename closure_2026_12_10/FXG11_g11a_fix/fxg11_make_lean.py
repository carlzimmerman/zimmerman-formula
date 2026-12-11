#!/usr/bin/env python3
"""FXG11: writes FXG11.lean (FXG11_core.lean + the printed numbers -> words) and FXG11_MUTATE.lean (one flag flipped).
    python3 -I -B fxg11_make_lean.py"""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, "fxg11.json"))); core = open(os.path.join(HERE, "FXG11_core.lean")).read()
LINE = 73683                       # chi2 line in milli-units, ceil(1000 * isf(0.01, 48)) = ceil(73682.6)
mi = lambda x: int(math.floor(1000 * x))
def words(mut=False, mut3=False):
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
    A2 = json.load(open(os.path.join(HERE, "fxg11_a2.json")))["A2"]
    s += ["-- A2 Model U: G11a on the registered KRR W1 cell (chi2 x 1000 floor above the line -> FAILS), budget E <= A (x 1e4), G10 rows beyond x_ta",
          "def wordU (g11aFails budgetOk g10Same : Bool) : Nat := if g11aFails || !budgetOk || !g10Same then 0 else 1"]
    for f in ("canonical", "alt"):
        for m in ("U", "U+a0"):
            c = A2[f"{m}|{f}"]["KRR W1 (registered)"]["chi2"]; t = m.replace("+", "p")
            cc = (LINE - 1) if (mut and f == "canonical" and m == "U") else mi(c)
            s.append(f"-- A2 {m} {f}: KRR W1 chi2 {c:.3f}")
            s.append(f"theorem a2_{t}_g11a_fails_{f} : LINE_ < {cc} := by decide")
        b = A2[f"budget|{f}"]["primary: M_ta >= bin 1's region"]; E = int(math.ceil(1e4 * b["E"])); A = int(math.floor(1e4 * b["A"]))
        s.append(f"theorem a2_budget_feasible_{f} : {E} ≤ {A} := by decide")
        s.append(f"theorem a2_g10_unchanged_{f} : ({A2[f'G10|{f}']['n_beyond']} : Nat) = 0 := by decide")
        cU = (LINE - 1) if (mut and f == "canonical") else mi(A2[f"U|{f}"]["KRR W1 (registered)"]["chi2"])
        s.append(f"theorem a2_word_{f} : wordU (decide (LINE_ < {cU})) (decide ({E} ≤ {A})) (decide (({A2[f'G10|{f}']['n_beyond']} : Nat) = 0)) = 0 := by decide")
    A3 = json.load(open(os.path.join(HERE, "fxg11_a3.json")))["A3"]
    s += ["-- A3 baryon-budget law: arm words (0 = FAILS) from KRR W1 chi2 (x 1000), budget, G10a, X-COP",
          "def wordBB (g11Fails budgetBroken g10Fails xcopMoved : Bool) : Nat := if g11Fails || budgetBroken || g10Fails || xcopMoved then 0 else 1"]
    xm = "false" if A3["xcop"]["word"] == "UNMOVED" else "true"
    for f in ("canonical", "alt"):
        for nm in ("A-T", "A-P", "B-T", "B-P"):
            c = A3[f"G11a|{nm}|{f}"]["KRR W1 (registered)"]["chi2"]; t = nm.replace("-", "")
            cc = (LINE - 1) if (mut3 and f == "canonical" and nm == "A-T") else mi(c)
            bb = "true" if A3[f"budget|{f}"][nm[0]]["word"] == "BROKEN" else "false"
            g10 = "true" if A3[f"G10a|{nm}|{f}"]["word"] == "FAILS" else "false"
            s.append(f"-- A3 {nm} {f}: KRR W1 chi2 {c:.3f}; budget {A3[f'budget|{f}'][nm[0]]['word']}; G10a {A3[f'G10a|{nm}|{f}']['word']}; X-COP {A3['xcop']['word']}")
            s.append(f"theorem a3_{t}_g11a_fails_{f} : LINE_ < {cc} := by decide")
            s.append(f"theorem a3_{t}_word_{f} : wordBB (decide (LINE_ < {cc})) {bb} {g10} {xm} = 0 := by decide")
    s += ["end FXG11W", "", "#print axioms FXG11A3.rule6_share", "#print axioms FXG11A3.readingA_per_region",
          "#print axioms FXG11A3.readingA_broken", "#print axioms FXG11A3.readingB_below", "#print axioms FXG11.mph_bounds", "#print axioms FXG11.xta_exponent", "#print axioms FXG11.budget_identity",
          "#print axioms FXG11.esd_le_point", "#print axioms FXG11.esd_eq_point_iff",
          "#print axioms FXG11.beta_bounds", "#print axioms FXG11.esd_offset_free", "#print axioms FXG11.layout_law_local",
          "#print axioms FXG11.layout_total", "#print axioms FXG11W.a_word_canonical", "#print axioms FXG11W.c_word_alt", ""]
    return "\n".join(s)
open(os.path.join(HERE, "FXG11.lean"), "w").write(core + words(False))
open(os.path.join(HERE, "FXG11_MUTATE.lean"), "w").write(core + words(True).replace("namespace FXG11W", "-- MUTATE: arm (a) canonical pass flag flipped to true; a_word_canonical must fail\nnamespace FXG11W"))
open(os.path.join(HERE, "FXG11_A2_MUTATE.lean"), "w").write(core + words(False).replace("namespace FXG11W", "-- MUTATE (A2): U canonical KRR W1 chi2 set one below the line; a2_U_g11a_fails_canonical must fail\nnamespace FXG11W", 1).replace(f"theorem a2_U_g11a_fails_canonical : LINE_ < {mi(json.load(open(os.path.join(HERE, 'fxg11_a2.json')))['A2']['U|canonical']['KRR W1 (registered)']['chi2'])}", f"theorem a2_U_g11a_fails_canonical : LINE_ < {LINE - 1}"))
open(os.path.join(HERE, "FXG11_A3_MUTATE.lean"), "w").write(core + words(False, True).replace("namespace FXG11W", "-- MUTATE (A3): A-T canonical KRR W1 chi2 set one below the line; a3_AT_g11a_fails_canonical must fail\nnamespace FXG11W", 1))
print("wrote FXG11.lean, FXG11_MUTATE.lean, FXG11_A2_MUTATE.lean, FXG11_A3_MUTATE.lean")

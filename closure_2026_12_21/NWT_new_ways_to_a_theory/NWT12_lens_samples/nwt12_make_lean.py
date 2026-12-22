#!/usr/bin/env python3
"""Writes NWT12.lean and its twin NWT12_MUTATE.lean from nwt12_grade.json: the word rule on the printed numbers (1e-4), and why a factor
common to data and model cannot make a disagreement. Lean certifies the logic, not the data or the code."""
import json, os
H = os.path.dirname(os.path.abspath(__file__)); J = json.load(open(os.path.join(H, "nwt12_grade.json"))); q = lambda x: f"({round(float(x) * 10000)}/10000 : ℚ)"
def body(neg):
    L = ["import Mathlib", "/-- Within 2 sigma. -/", "def ok (d s : ℚ) : Prop := |d| ≤ 2 * s"]; n = 0
    def th(name, st, pos=True):
        nonlocal n; n += 1; keep = pos != neg; L.append(f"theorem {name} : {'' if keep else '¬ '}({st}) := by norm_num [ok, abs_le]")
    common = "theorem common_factor (c d m : ℝ) (hc : c ≠ 0) (hm : m ≠ 0) : (c * d) / (c * m) = d / m"
    L.append(common + (" := by field_simp" if not neg else " + 1 := by field_simp")); n += 1
    for f in ("canonical", "alt"):
        for c, r in J["singles"][f].items():
            th(f"{f}_{c}_not_alone", f"¬ (ok {q(r['D'][3])} {q(r['sD'][3])} ∧ ok {q(r['D'][4])} {q(r['sD'][4])} ∧ (1/100 : ℚ) ≤ {q(r['p'])})")
        s = J["sets"][f]["smallest"][0]; th(f"{f}_CUT_LEAK_carries", f"ok {q(s['D'][3])} {q(s['sD'][3])} ∧ ok {q(s['D'][4])} {q(s['sD'][4])} ∧ (1/100 : ℚ) ≤ {q(s['p'])}")
    return "\n".join(L) + "\n", n
for neg, fn in ((False, "NWT12.lean"), (True, "NWT12_MUTATE.lean")):
    t, n = body(neg); open(os.path.join(H, fn), "w").write(t); print(fn, n, "theorems")

#!/usr/bin/env python3
"""Writes LIP2.lean and LIP2_MUTATE.lean from lip2.json: the printed numbers (A and sigma to 1e-4, chi^2 to 0.1,
p rounded up to 1e-4) and the word rules. The twin negates every statement and must fail to build."""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__)); J = json.load(open(os.path.join(HERE, "lip2.json")))
q4 = lambda x: f"({round(x * 10000)}/10000 : ℚ)"; q1 = lambda x: f"({round(x * 10)}/10 : ℚ)"
S = []   # (name, statement)
def grade(tag, r):
    for form, groups in (("abs", ("G100", "G200", "G300", "G1M", "G3M")), ("shape", ("G300", "G1M", "G3M"))):
        for g in groups:
            e = r[form.upper()][g]; st = f"|{q4(e['A'])} - 1| ≤ 2 * {q4(e['sigma'])}"; S.append((f"{tag}_{form}_{g}", st if e["pass_"] else f"¬ ({st})"))
        p = r[f"{form.upper()}_p"]; pu = f"({max(1, math.ceil(p * 10000))}/10000 : ℚ)"
        S.append((f"{tag}_{form}_chi2_p", f"(1/100 : ℚ) ≤ {pu}" if p >= 0.01 else f"{pu} < (1/100 : ℚ)"))
for f in ("canonical", "alt"): grade(f"formB_{f}", J["formB"][f]["grade"])
for n in ("L0", "L3"): grade(n, J["lines"][n]["grade"])
for f in ("canonical", "alt"):
    b = J["formB"][f]["grade"]; parts = []
    for n in ("L0", "L1", "L2", "L3", "L3u", "L3s", "L3c"):
        g = J["lines"][n]["grade"]; st = f"(9 : ℚ) ≤ {q1(g['ABS_chi2'])} - {q1(b['ABS_chi2'])}"; S.append((f"{f}_closer_{n}", st)); parts.append(st)
        d = g["SHAPE_chi2"] - b["SHAPE_chi2"]; e = f"{q1(g['SHAPE_chi2'])} - {q1(b['SHAPE_chi2'])}"
        S.append((f"{f}_shape_{n}", f"(9 : ℚ) ≤ {e}" if d >= 9 else (f"{e} ≤ (-9 : ℚ)" if d <= -9 else f"|{e}| < (9 : ℚ)")))
    S.append((f"{f}_lane_word_every_line", " ∧ ".join(f"({p})" for p in parts)))
S.append(("k2_cross", f"(1/100 : ℚ) ≤ {q4(J['checks']['K2']['p'])}")); S.append(("k3_li_effect", f"(2 : ℚ) ≤ {q4(J['checks']['K3']['z'])}"))
HEAD = ("/- LIP2 certificate: printed numbers and the word rules. Form B as LIP1 (SPLIT on both footings). LCDM lines L0 and L3\n"
        "   fail every radius group on the absolute profile. Dchi2 = chi2(LCDM line) - chi2(form B) >= 9 on the absolute profile\n"
        "   against all seven lines, on each footing -> LIP2-FORM-B-CLOSER-EVERY-LINE. Arithmetic on printed values only. -/\nimport Mathlib\n")
open(os.path.join(HERE, "LIP2.lean"), "w").write(HEAD + "".join(f"theorem {n} : {s} := by norm_num [abs_le]\n" for n, s in S))
open(os.path.join(HERE, "LIP2_MUTATE.lean"), "w").write(HEAD + "".join(f"theorem {n} : ¬ ({s}) := by norm_num [abs_le]\n" for n, s in S))
print(len(S), "theorems")

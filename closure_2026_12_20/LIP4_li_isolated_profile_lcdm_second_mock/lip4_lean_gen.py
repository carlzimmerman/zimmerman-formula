#!/usr/bin/env python3
"""Writes LIP4.lean and LIP4_MUTATE.lean from lip4.json and LIP2's lip2.json: the printed numbers (A and sigma to 1e-4,
chi^2 to 0.1, p rounded up to 1e-4), each line's head-to-head label against form B, the lane word rule and the
between-mocks label.
The twin negates every statement and must fail to build."""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__)); J = json.load(open(os.path.join(HERE, "lip4.json")))
J2 = json.load(open(os.path.join(HERE, "..", "LIP2_li_isolated_profile_lcdm", "lip2.json")))
q4 = lambda x: f"({round(x * 10000)}/10000 : ℚ)"; q1 = lambda x: f"({round(x * 10)}/10 : ℚ)"
S = []
def grade(tag, r):
    for form, groups in (("abs", ("G100", "G200", "G300", "G1M", "G3M")), ("shape", ("G300", "G1M", "G3M"))):
        for g in groups:
            e = r[form.upper()][g]; st = f"|{q4(e['A'])} - 1| ≤ 2 * {q4(e['sigma'])}"; S.append((f"{tag}_{form}_{g}", st if e["pass_"] else f"¬ ({st})"))
        p = r[f"{form.upper()}_p"]; pu = f"({max(1, math.ceil(p * 10000))}/10000 : ℚ)"
        S.append((f"{tag}_{form}_chi2_p", f"(1/100 : ℚ) ≤ {pu}" if p >= 0.01 else f"{pu} < (1/100 : ℚ)"))
def hh(c_line, c_b):
    a, b = round(c_line * 10), round(c_b * 10); e = f"({a}/10 : ℚ) - ({b}/10 : ℚ)"; d = (a - b) / 10
    return (f"(9 : ℚ) ≤ {e}" if d >= 9 else (f"{e} ≤ (-9 : ℚ)" if d <= -9 else f"|{e}| < (9 : ℚ)")), ("FORM B CLOSER" if d >= 9 else ("LCDM CLOSER" if d <= -9 else "NOT SEPARATED"))
for n in ("LM0", "LM", "LMv1", "LMn"): grade(n, J["lines"][n]["grade"])
words = {}
for f in ("canonical", "alt"):
    b = J2["formB"][f]["grade"]; lab = {}; st = {}
    for n in ("LM0", "LM", "LMn", "LMv1", "LMf", "LMs", "LM5", "LMa", "LMb"):
        g = J["lines"][n]["grade"]; st[n], lab[n] = hh(g["ABS_chi2"], b["ABS_chi2"]); S.append((f"{f}_abs_{n}", st[n])); S.append((f"{f}_shape_{n}", hh(g["SHAPE_chi2"], b["SHAPE_chi2"])[0]))
    if lab["LM"] == "LCDM CLOSER": w = "LIP4-LCDM-MOCK-CLOSER"; S.append((f"{f}_lane_word", st["LM"]))
    elif lab["LM"] == lab["LMv1"] == lab["LMn"] == "FORM B CLOSER": w = "LIP4-FORM-B-CLOSER-THAN-MOCK"; S.append((f"{f}_lane_word", f"({st['LM']}) ∧ ({st['LMv1']}) ∧ ({st['LMn']})"))
    else:
        w = "LIP4-NOT-SEPARATED"
        a = round(J["lines"]["LM"]["grade"]["ABS_chi2"] * 10); bb = round(b["ABS_chi2"] * 10); e = f"({a}/10 : ℚ) - ({bb}/10 : ℚ)"
        S.append((f"{f}_lane_word_not_lcdm", f"¬ ({e} ≤ (-9 : ℚ))"))
        fails = [n for n in ("LM", "LMv1", "LMn") if lab[n] != "FORM B CLOSER"]
        aa = round(J["lines"][fails[0]]["grade"]["ABS_chi2"] * 10); S.append((f"{f}_lane_word_not_all_formB_{fails[0]}", f"¬ ((9 : ℚ) ≤ ({aa}/10 : ℚ) - ({bb}/10 : ℚ))"))
    words[f] = w
    assert J["words"][f]["would_be"] == w, (f, w, J["words"][f])
B = J["info"]["between_mocks"]; a_, b_, s_ = round(B["A_second"] * 10000), round(B["A_first"] * 10000), round(B["sigma_s"] * 10000)
st = f"|({a_}/10000 : ℚ) - ({b_}/10000 : ℚ)| ≤ 2 * ({s_}/10000 : ℚ)"; agree = abs(a_ - b_) <= 2 * s_
assert agree == (B["label"] == "MOCKS AGREE"), B
S.append(("between_mocks", st if agree else f"¬ ({st})"))
HEAD = ("/- LIP4 certificate: printed numbers and the word rules. Second-mock LCDM lines (Simba centrals kept by the\n"
        f"   veto) graded on Li et al.'s profile; head to head against form B from LIP2. Lane words: canonical {words['canonical']},\n"
        f"   alt {words['alt']}. Arithmetic on printed values only. -/\nimport Mathlib\n")
open(os.path.join(HERE, "LIP4.lean"), "w").write(HEAD + "".join(f"theorem {n} : {s} := by norm_num [abs_le]\n" for n, s in S))
open(os.path.join(HERE, "LIP4_MUTATE.lean"), "w").write(HEAD + "".join(f"theorem {n} : ¬ ({s}) := by norm_num [abs_le]\n" for n, s in S))
print(len(S), "theorems; words", words)

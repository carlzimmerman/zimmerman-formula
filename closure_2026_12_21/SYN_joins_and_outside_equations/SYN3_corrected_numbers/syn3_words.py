#!/usr/bin/env python3
"""SYN3: three groups of words put through their own rules with only the corrected number changed. Each block first returns the stored word.
 A  LIP3, LIP4 (20 December): form B's chi-square on Li et al.'s lenses, from LIP1's mass scale to the scale of NWT12R (case A, and its other cases)
 B  CLD02: the loss curve's words on the corrected cluster rows
 C  CSW: which side of the switch, same shifts, corrected rows and errors
python3 -B syn3_words.py -> syn3_words.out, .json. Reads only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, sys, math, warnings
import numpy as np
warnings.filterwarnings("ignore"); sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); D21 = os.path.dirname(os.path.dirname(HERE)); D20 = os.path.join(os.path.dirname(D21), "closure_2026_12_20"); OUT, RES, KA = [], {}, []
def P(s=""): print(s, flush=True); OUT.append(s)
J = lambda *p: json.load(open(os.path.join(*p)))
hh = lambda d: "FORM B CLOSER" if d >= 9.0 else ("LCDM CLOSER" if d <= -9.0 else "NOT SEPARATED")      # lip3.py:236, lip4.py:112
def lane(L, a, b, c): return f"{L}-LCDM-MOCK-CLOSER" if a == "LCDM CLOSER" else f"{L}-FORM-B-CLOSER-THAN-MOCK" if a == b == c == "FORM B CLOSER" else f"{L}-NOT-SEPARATED"
B = J(D21, "NWT_new_ways_to_a_theory", "NWT12R_blind_review", "blind_ratio.json")
P("A. LIP3 and LIP4: chi-square of the LCDM line minus form B's; the word needs +9 for LM, LMv1 and LMn")
for L, d, alts in (("LIP3", "LIP3_li_isolated_profile_lcdm_mock/lip3.json", ("LMf", "LMt", "LMa", "LMb")), ("LIP4", "LIP4_li_isolated_profile_lcdm_second_mock/lip4.json", ("LMf", "LMs", "LM5", "LMa", "LMb"))):
    q = J(D20, d)
    for ft in ("canonical", "alt"):
        base = B[ft]["LIP1 as run (+0.095, early +0.15)"]["ABS_chi2"]
        for c, v in B[ft].items():
            dd = {n: x["dchi2_abs"] + base - v["ABS_chi2"] for n, x in q["head_to_head"][ft].items()}; h = {n: hh(x) for n, x in dd.items()}; w = lane(L, h["LM"], h["LMv1"], h["LMn"])
            fr = any(lane(L, h[n], h["LMv1"], h["LMn"]) != w for n in alts) or (w.endswith("LCDM-MOCK-CLOSER") and not h["LMv1"] == h["LMn"] == "LCDM CLOSER"); RES[f"{L}|{ft}|{c}"] = dict(word=w, fragile=fr, d=dd)
            if c.startswith("LIP1"): KA.append(w == q["words"][ft]["would_be"] and fr == q["words"][ft]["fragile"])
            P(f"  {L} {ft:9s} {c[:46]:46s} form B {v['ABS_chi2']:6.1f} | LM {dd['LM']:+6.1f} LMv1 {dd['LMv1']:+6.1f} LMn {dd['LMn']:+6.1f} LMf {dd['LMf']:+6.1f} | {w}{' (FRAGILE)' if fr else ''}")
P(f"known answer: the unmodified numbers return the four stored words: {'PASS' if all(KA) else 'FAIL'}")
CD = os.path.join(D21, "CLD_ten_cluster_doors"); src = open(os.path.join(CD, "cld_combine.py")).read(); i = src.index("def pulls("); g = {"__file__": os.path.join(CD, "cld_combine.py"), "__name__": "ro"}; sys.path.insert(0, CD); exec(compile(src[:i], "cld_combine_head", "exec"), g); run, CJ = g["run"], g["CJ"]
SUP = ("c03", "c06", "c07", "c09"); H = (.672, .686)
P("\nB. CLD02's words: chi-square without | with the loss curve (17 rows; the word HURTS / HELPS needs a change of 4 in both h cells)")
for lab, on, kw in (("JCF1's rows as CLD02 used them", (), dict(fixA=False)), ("XXL's stars, X-COP, HSC, KiDS errors corrected", (), {}), ("every supported correction", SUP, {})):
    for m in ("formb", "lcdm"):
        a, b = ([run(m, h=h, on=on + x, gal=False, **kw) for h in H] for x in ((), ("c02",))); ch = [y["chi2"] - x["chi2"] for x, y in zip(a, b)]; w = "HURTS" if min(ch) >= 4 else "HELPS" if max(ch) <= -4 else "NO CHANGE"; RES[f"CLD02|{lab}|{m}"] = dict(chi=[[x["chi2"], y["chi2"]] for x, y in zip(a, b)], p=[y["p"] for y in b], word=w)
        P(f"  {lab:48s} {m:5s} {a[0]['chi2']:.2f} / {a[1]['chi2']:.2f} | {b[0]['chi2']:.2f} / {b[1]['chi2']:.2f}, p {b[0]['p']:.3f} / {b[1]['p']:.3f} {b[0]['word']} / {b[1]['word']} | change {ch[0]:+.2f} / {ch[1]:+.2f} {w}")
P("\nC. CSW, 10 clean rows: change of chi-square with the switch moved, stored shifts put on corrected rows")
q = J(D21, "CSW_which_side_of_the_switch", "csw_grade.json")["footings"]; NC = ["eFEDS 2e14", "eFEDS 5e13", "XXL", "LoCuSS", "CCCP", "CLASH", "SPT"]
def cs(ft, h, sh, on, fixA):
    g["L"]["x04"] = {"formb": {k: {str(h): [v, 0.0]} for k, v in sh.items()}}; o = run("formb", ft, h, on=on + ("x04",), fixA=fixA, gal=False); keep = np.array([i for i in range(len(o["r"])) if o["names"][i] not in NC]); x = CJ.evaluate(o["r"], o["S"], o["T"], keep); return x[0]
for lab, on, fa in (("as CSW ran it", (), False), ("JCF1's own errors corrected", (), True), ("every supported correction", SUP, True)):
    for ft in ("canonical", "alt"):
        z = {h: cs(ft, h, {}, on, fa) for h in H}; o = {}
        for k, v in q[ft]["scan"].items():
            if "v*" in k: o[k] = [cs(ft, h, v["shifts"][str(h)], on, fa) - z[h] for h in H]
        hit = [k for k in o if max(o[k]) >= 4]; c1 = o["1 v*"]; w = "HELPS" if max(c1) <= -4 else "HURTS" if max(c1) >= 4 else "NO CHANGE"; RES[f"CSW|{lab}|{ft}"] = dict(change=o, part1=w, limit=hit[:1])
        if lab.startswith("as CSW"): KA.append(all(abs(o[k][j] - q[ft]["scan"][k]["clean"][str(h)][1]) < .01 for k in o for j, h in enumerate(H)))
        P(f"  {lab:30s} {ft:9s} base {z[.672]:.2f} / {z[.686]:.2f} | " + "; ".join(f"{k} {a:+.1f}/{b:+.1f}" for k, (a, b) in o.items() if k != "0 v*") + f" | Part 1 {w}; Part 2 limit {hit[0] if hit else 'none up to 3'}")
P(f"known answer: CSW's stored changes on both footings: {'PASS' if all(KA[-2:]) else 'FAIL'}")
P("the control of CSW on the same rows: syn3_csw_twin.out")
json.dump(RES, open(os.path.join(HERE, "syn3_words.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "syn3_words.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if all(KA) else 1)

#!/usr/bin/env python3
"""FBR1 AMENDMENT A4, row 12: reproduction (fix off, null twin) against RGK1's committed rgk1_ko2B_A_c.json, then RGK1's
own word rule (rgk1_ko2_grade.py line 42: |d| <= 2 LAYOUT CONSISTENT, else LAYOUT MISSES) on the committed layout and
on the fixed one, per footing, type and design. Information only. Adopts nothing. kappa = 1/2 and 5.41 FITTED."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RGK = os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule")
KO2 = os.path.join(REPO, "closure_2026_11_09", "KO2_kids_own_field_by_type")
OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
K = json.load(open(os.path.join(KO2, "ko2.json")))["foot"]
C = json.load(open(os.path.join(RGK, "rgk1_ko2B_A_c.json")))
R = {n: json.load(open(os.path.join(HERE, f"fbr1_ko2B_A_c{n}.json"))) for n in ("", "_EXCL", "_EXCL_RSC0")}
FOOT = ("canonical", "alt"); TYP = ("late", "early"); DES = {"primary": "primary", "untied": "B3 untied"}
def dev(a, b):
    m = 0.0
    for f in FOOT:
        for des in a["foot"][f]:
            for tag, v in a["foot"][f][des].items():
                if not isinstance(v, dict): continue
                for t in TYP:
                    if t in v and isinstance(v[t], dict):
                        for q in ("R", "s"):
                            if q in v[t]:
                                x, y = v[t][q], b["foot"][f][des][tag][t][q]; m = max(m, abs(x - y) / max(abs(y), 1e-300))
    return m
d_off, d_null = dev(R[""], C), dev(R["_EXCL_RSC0"], C)
ok = d_off <= 1e-9 and d_null <= 1e-9 and all(R["_EXCL"]["checks"].values())
P(f"Reproduction, fix off vs RGK1 committed: max rel dev {d_off:.1e} -> {'PASS' if d_off <= 1e-9 else 'FAIL'}")
P(f"Null twin (fix on, r_ta x 0) vs RGK1 committed: max rel dev {d_null:.1e} -> {'PASS' if d_null <= 1e-9 else 'FAIL'}")
P(f"Fixed run checks: {sum(R['_EXCL']['checks'].values())} of {len(R['_EXCL']['checks'])} pass; pairs inside r_ta (real + shuffles, per footing): {R['_EXCL'].get('FBR1_A4', {}).get('pairs_inside_rta')}")
if not ok:
    P("A reproduction or a check failed: no word is printed."); sys.exit(1)
def word(f, des, t, run):
    dat = K[f]["fits"][DES[des]]["R"][t]; Rd, st = dat["R"], dat["s_tot"]; Ra = run["foot"][f][des]["noiseless"][t]["R"]; d = (Rd - Ra) / st
    w = "LAYOUT CONSISTENT" if abs(d) <= 2 else ("LAYOUT MISSES (data above)" if d > 2 else "LAYOUT MISSES (data below)")
    return dict(R_data=Rd, s_tot=st, R_pred=Ra, d=d, word=w)
RES = dict(lane="FBR1 A4 row 12", reproduction=dict(off=d_off, null=d_null), rows={})
P("\n| footing | type | design | R_data +- s_tot | RGK1 R_pred, d, word | fixed R_pred, d, word | word moves? |")
P("|---|---|---|---|---|---|---|")
for f in FOOT:
    for t in TYP:
        for des in DES:
            a, b = word(f, des, t, C), word(f, des, t, R["_EXCL"]); mv = a["word"] != b["word"]
            RES["rows"][f"{f}|{t}|{des}"] = dict(committed=a, fixed=b, word_moves=mv, dR_pred=b["R_pred"] - a["R_pred"], dd=b["d"] - a["d"])
            P(f"| {f} | {t} | {des} | {a['R_data']:.3f} +- {a['s_tot']:.3f} | {a['R_pred']:.3f}, {a['d']:+.2f}, {a['word']} | "
              f"{b['R_pred']:.3f}, {b['d']:+.2f}, {b['word']} | {'YES' if mv else 'no'} (R_pred {b['R_pred'] - a['R_pred']:+.3f}, d {b['d'] - a['d']:+.2f}) |")
json.dump(RES, open(os.path.join(HERE, "fbr1_r12_grade.json"), "w"), indent=1)
open(os.path.join(HERE, "fbr1_r12_grade.out"), "w").write("\n".join(OUT) + "\n")

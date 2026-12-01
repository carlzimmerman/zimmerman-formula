#!/usr/bin/env python3
"""L3K1 Q5 words (CRITERIA.md section Q5), graded as RGK1's rgk1_ko2_grade.py grades (d = (R_data - R_pred)/s_tot, primary design
decides, untied B3 can add FRAGILE, flag NOT SEPARATED FROM THE LAW if |R_pred - floor| < 2 s_tot). Reads KO2's ko2.json (data R,
s_tot, floor) and this lane's l3k1_ko2B_LAW.json (KA-K5) and l3k1_ko2B_L3K1.json.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
K = json.load(open(os.path.join(REPO, "closure_2026_11_09", "KO2_kids_own_field_by_type", "ko2.json")))["foot"]
LAW = json.load(open(os.path.join(HERE, "l3k1_ko2B_LAW.json"))); MU = json.load(open(os.path.join(HERE, "l3k1_ko2B_L3K1.json")))
FOOT = ("canonical", "alt"); TYP = ("late", "early"); DES = {"primary": "primary", "untied": "B3 untied"}
OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
RES = dict(lane="L3K1", question="Q5 KiDS stack (RGK1's chain), plant = own-field phantom of the static mu")
ka = {}
for f in FOOT:
    for t in TYP:
        floor = K[f]["floor"]["primary"][t][0]; R = LAW["foot"][f]["primary"]["noiseless"][t]["R"]; ka[f"{f}|{t}"] = (R, floor, abs(R - floor) <= 0.01)
kk5 = all(v[2] for v in ka.values()) and all(LAW["checks"].values()) and all(MU["checks"].values())
P("KA-K5 LAW plant through the modified machinery vs ko2.json's floor (primary, noiseless): " + "; ".join(f"{k} {v[0]:.4f} vs {v[1]:.4f}" for k, v in ka.items())
  + f"; run checks LAW {sum(LAW['checks'].values())}/{len(LAW['checks'])}, L3K1 {sum(MU['checks'].values())}/{len(MU['checks'])} -> {'PASS' if kk5 else 'FAIL'}")
RES["KA_K5"] = dict(rows={k: list(v) for k, v in ka.items()}, ok=kk5)
if not kk5:
    P("A known answer fails: no word."); RES["word"] = None
else:
    RES["rows"] = {}; RES["word"] = {}
    P("\n| footing | type | design | R_data +- s_tot | R_pred (L3K1) | d | floor (law) | law d | word |"); P("|---|---|---|---|---|---|---|---|---|")
    for f in FOOT:
        for t in TYP:
            rr = {}
            for des in ("primary", "untied"):
                dat = K[f]["fits"][DES[des]]["R"][t]; Rd, st = dat["R"], dat["s_tot"]; Rp = MU["foot"][f][des]["noiseless"][t]["R"]
                floor = K[f]["floor"]["primary"][t][0]; d = (Rd - Rp) / st
                w = "MU CONSISTENT" if abs(d) <= 2 else ("MU MISSES (data above)" if d > 2 else "MU MISSES (data below)")
                flag = abs(Rp - floor) < 2 * st
                rr[des] = dict(R_data=Rd, s_tot=st, R_pred=Rp, d=d, floor=floor, d_law=(Rd - floor) / st, word=w, not_separated=bool(flag),
                               R_noisy=MU["foot"][f][des]["with WX noise"][t]["R"])
                P(f"| {f} | {t} | {des} | {Rd:.3f} +- {st:.3f} | {Rp:+.3f} | {d:+.2f} | {floor:.4f} | {(Rd - floor) / st:+.2f} | {w}{', NOT SEPARATED FROM THE LAW' if flag else ''} |")
            p = rr["primary"]; full = p["word"] + (", NOT SEPARATED FROM THE LAW" if p["not_separated"] else "") + (", FRAGILE (untied B3)" if rr["untied"]["word"] != p["word"] else "")
            RES["rows"][f"{f}|{t}"] = rr; RES["word"][f"{f}|{t}"] = full
    P("")
    for f in FOOT:
        g = all(RES["word"][f"{f}|{t}"].startswith("MU CONSISTENT") for t in TYP)
        RES["word"][f] = "PASSES" if g else "FAILS"
        P(f"[{f}] late: {RES['word'][f + '|late']}; early: {RES['word'][f + '|early']} -> Q5 {RES['word'][f]}")
json.dump(RES, open(os.path.join(HERE, "l3k1_ko2_grade.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "l3k1_ko2_grade.out"), "w").write("\n".join(OUT) + "\nkappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.\n")
sys.exit(0 if kk5 else 1)

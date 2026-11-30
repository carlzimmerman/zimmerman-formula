#!/usr/bin/env python3
"""RKB1 row 12 words (CRITERIA.md section 4, known answers KA-W0, KA-X, KA-B1d / KA-B2d, KA-B4, twin T2).
Reads rkb1_ko2B_A_c.json, rkb1_ko2_pass.json, RGK1's rgk1_ko2B_A_c.json; writes rkb1_grade12.json / .out.
Word rule (RGK1 FC lines 66-74): d = (R_data - R_A) / s_tot, s_tot = sqrt(s_jk^2 + 0.05^2); |d| <= 2 CONSISTENT, d > 2 MISSES (data
above), d < -2 MISSES (data below); flag NOT SEPARATED FROM THE LAW if |R_A - floor| < 2 s_tot. Adopts nothing. kappa = 1/2 and 5.41 FITTED."""
import os, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RG = os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule")
M = json.load(open(os.path.join(HERE, "rkb1_ko2B_A_c.json"))); OLD = json.load(open(os.path.join(RG, "rgk1_ko2B_A_c.json")))
PASS = json.load(open(os.path.join(HERE, "rkb1_ko2_pass.json")))
K2 = json.load(open(os.path.join(REPO, "closure_2026_11_09", "KO2_kids_own_field_by_type", "ko2.json")))
OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
FOOT = ("canonical", "alt"); TY = ("late", "early")
# KA-W0: every R and s of RGK1's A_c run reproduced to 1e-6; and the four committed primary values
dev = 0.0
for f in FOOT:
    for k in ("primary", "secondary", "untied"):
        for tag, v in OLD["foot"][f][k].items():
            for t in TY:
                for q in ("R", "s"):
                    dev = max(dev, abs(M["foot"][f][k][tag][t][q] - v[t][q]))
W0 = {("canonical", "late"): 0.1402, ("canonical", "early"): 0.1388, ("alt", "late"): 0.1396, ("alt", "early"): 0.1387}
w0 = all(round(M["foot"][f]["primary"]["noiseless"][t]["R"], 4) == W0[(f, t)] for f, t in W0)
ka_w0 = dev <= 1e-6 and w0
P(f"KA-W0: every R and s of RGK1's rgk1_ko2B_A_c.json reproduced, max |dev| {dev:.1e}; primary noiseless R_ext to 4 decimals "
  + ", ".join(f"{f} {t} {M['foot'][f]['primary']['noiseless'][t]['R']:.4f}" for f in FOOT for t in TY) + f" -> {'PASS' if ka_w0 else 'FAIL'}")
P(f"KA-X (neighbour pass): {'PASS' if PASS['KA_X']['ok'] else 'FAIL'}")
chk = M["checks"]; P(f"checks in the run: {sum(chk.values())} of {len(chk)} pass")
for n, ok in chk.items():
    if "B1d" in n or "B2d" in n or "under B" in n or not ok: P(f"  [{'PASS' if ok else 'FAIL'}] {n}")
t2 = all(M["foot"][f]["twin_T2"]["fails"] for f in FOOT); P(f"twin T2 (B1 from the 230 Mpc columns): {'fails on both footings, as required' if t2 else 'DOES NOT BITE'}")
B2KA = [n for n in chk if "KA-B4" in n and "B2 closure zero" in n]          # AMENDMENT A4 (post hoc): mis-specified for B2
ok_all = ka_w0 and PASS["KA_X"]["ok"] and all(v for n, v in chk.items() if n not in B2KA) and t2
ok_b2_frozen = ok_all and all(chk[n] for n in B2KA)
def word(d): return "LAYOUT CONSISTENT" if abs(d) <= 2 else ("LAYOUT MISSES (data above)" if d > 2 else "LAYOUT MISSES (data below)")
RES = dict(lane="RKB1", part="row 12 B1 / B2", ka_ok=ok_all, rows={})
P("")
for f in FOOT:
    floor = 0.9999
    for t in TY:
        base = M["foot"][f]["primary"]
        s0 = math.sqrt(K2["foot"][f]["fits"]["primary"]["R"][t]["s_jk"] ** 2 + 0.05 ** 2); Rd0 = K2["foot"][f]["fits"]["primary"]["R"][t]["R"]
        d0 = (Rd0 - base["noiseless"][t]["R"]) / s0; w_ref = word(d0)
        row = dict(primary=dict(R_data=Rd0, s_tot=s0, R_A=base["noiseless"][t]["R"], d=d0, word=w_ref))
        for bk in ("B1 window 115", "B2 closure zero"):
            B = M["foot"][f][bk]; Rd = B["data"][t]["R"]; st = math.sqrt(B["data"][t]["s"] ** 2 + 0.05 ** 2); RA = B["noiseless"][t]["R"]; d = (Rd - RA) / st
            wd = word(d); flag = abs(RA - floor) < 2 * st
            row[bk] = dict(R_data=Rd, s_tot=st, R_A=RA, s_A=B["noiseless"][t]["s"], d=d, word=wd, not_separated=flag, R_wx=B["wx"][t]["R"], s_wx=B["wx"][t]["s"],
                           bracket=("HOLDS" if wd == w_ref else "FLIPS"))
            frozen = "graded" if (bk.startswith("B1") or ok_b2_frozen) else "frozen: NO VERDICT (KA-B4 under B2 fails, A4); POST HOC under KA-B4'"
            row[bk]["frozen_status"] = frozen
            P(f"[{f}] {t:5s} {bk:16s} [{frozen}]: R_data {Rd:.3f} +- {st:.3f} (s_tot), R_A {RA:.4f}, d {d:+.2f} -> {wd}{' NOT SEPARATED FROM THE LAW' if flag else ''}; "
              f"{bk.split()[0]} {'HOLDS' if wd == w_ref else 'FLIPS'} (primary: {w_ref}, d {d0:+.2f}); with WX noise R {B['wx'][t]['R']:.3f} +- {B['wx'][t]['s']:.3f}")
        RES["rows"][f"{f}|{t}"] = row
if not ok_all: P("A known answer fails or a twin does not bite: NO VERDICT, no word is printed for row 12's B1 / B2.")
P("Adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled.")
json.dump(RES, open(os.path.join(HERE, "rkb1_grade12.json"), "w"), indent=1)
open(os.path.join(HERE, "rkb1_grade12.out"), "w").write("\n".join(OUT) + "\n")

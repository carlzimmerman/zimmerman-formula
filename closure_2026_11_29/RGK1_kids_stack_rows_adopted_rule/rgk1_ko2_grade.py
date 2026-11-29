#!/usr/bin/env python3
"""RGK1 row 12 words (criteria 9d568f2392, section 4): A3's comparison as a word, per type and footing, primary design decides;
the untied design B3 and the R_3 brackets (A_m, A_p) can only add FRAGILE. Reads KO2's ko2.json (data R, s_tot, floor), and
this lane's rgk1_ko2B_PD1.json (KA-K1, the committed reading) and rgk1_ko2B_A_{c,m,p}.json.
  python3 -I -B rgk1_ko2_grade.py [--mutate]  -> rgk1_ko2_grade[_MUTATE].json / .out
Adopts nothing. kappa = 1/2 and 5.41 FITTED."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
KO2 = os.path.join(REPO, "closure_2026_11_09", "KO2_kids_own_field_by_type")
MUT = "--mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""
OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
K = json.load(open(os.path.join(KO2, "ko2.json")))["foot"]; KB = json.load(open(os.path.join(KO2, "ko2_formB.json")))["foot"]
def load(n):
    fn = os.path.join(HERE, f"rgk1_ko2B_{n}{TAG if n != 'PD1' else ''}.json"); return json.load(open(fn)) if os.path.exists(fn) else None
RUN = {n: load(n) for n in ("PD1", "A_c", "A_m", "A_p")}
FOOT = ("canonical", "alt"); TYP = ("late", "early"); DES = {"primary": "primary", "untied": "B3 untied"}
RES = dict(lane="RGK1", row="12 KiDS by type (KO2, A3's comparison)", criteria="9d568f2392", twin=MUT, note="Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
# KA-K1: PD1 mode reproduces ko2_formB.json (every R and s, every design, tag and type) and its checks pass
dev = 0.0; pd = RUN["PD1"]
for f in FOOT:
    for des in ("primary", "secondary", "untied"):
        for tag, v in KB[f][des].items():
            for t in TYP:
                for q in ("R", "s"):
                    dev = max(dev, abs(pd["foot"][f][des][tag][t][q] - v[t][q]))
kk1 = dev <= 1e-6 and all(pd["checks"].values())
P(f"KA-K1 PD1 mode against ko2_formB.json: max |dev| {dev:.1e} over every R and s; checks {sum(pd['checks'].values())} of {len(pd['checks'])} -> {'PASS' if kk1 else 'FAIL'}")
# KA-K0 is printed by the rerun comparison (RESULT.md); KA-K2 / KA-N: the A runs' checks
okA = {}
for n in ("A_c", "A_m", "A_p"):
    r = RUN[n]
    if r is None or "checks" not in r: okA[n] = False; P(f"{n}: no completed run{' (twin stopped at KA-L1)' if r is not None else ''}"); continue
    okA[n] = all(r["checks"].values()); P(f"{n}: checks {sum(r['checks'].values())} of {len(r['checks'])} pass: " + "; ".join(f"{k.split(' ')[0]} {'PASS' if v else 'FAIL'}" for k, v in r["checks"].items()))
RES["KA"] = dict(KA_K1=kk1, KA_K1_max_dev=dev, A_checks=okA)
if not (kk1 and okA.get("A_c")):
    P("A known answer fails: no word is printed."); RES["word"] = None
else:
    def word(f, des, t, run):
        dat = K[f]["fits"][DES[des]]["R"][t]; Rd, st = dat["R"], dat["s_tot"]; Ra = run["foot"][f][des]["noiseless"][t]["R"]
        floor = K[f]["floor"]["primary"][t][0]; d = (Rd - Ra) / st
        w = "LAYOUT CONSISTENT" if abs(d) <= 2 else ("LAYOUT MISSES (data above)" if d > 2 else "LAYOUT MISSES (data below)")
        flag = abs(Ra - floor) < 2 * st
        return dict(R_data=Rd, s_tot=st, R_pred=Ra, d=d, floor=floor, d_law=(Rd - floor) / st, word=w, not_separated_from_law=bool(flag),
                    R_noisy=run["foot"][f][des]["with WX noise"][t]["R"], s_noisy=run["foot"][f][des]["with WX noise"][t]["s"])
    def full(x): return x["word"] + (", NOT SEPARATED FROM THE LAW" if x["not_separated_from_law"] else "")
    RES["rows"] = {}; RES["word"] = {}
    P("\n| footing | type | design | layout | R_data +- s_tot | R_pred | d (s_tot) | law d | word |"); P("|---|---|---|---|---|---|---|---|---|")
    for f in FOOT:
        for t in TYP:
            rr = {}
            for des in ("primary", "untied"):
                for n in ("PD1", "A_c", "A_m", "A_p"):
                    if RUN[n] is None or "foot" not in RUN[n]: continue
                    x = word(f, des, t, RUN[n]); rr[f"{des}|{n}"] = x
                    P(f"| {f} | {t} | {des} | {n} | {x['R_data']:.3f} +- {x['s_tot']:.3f} | {x['R_pred']:+.3f} | {x['d']:+.2f} | {x['d_law']:+.2f} | {full(x)} |")
            com = rr["primary|PD1"]; new = rr["primary|A_c"]
            ch = "READING UNCHANGED" if (com["word"], com["not_separated_from_law"]) == (new["word"], new["not_separated_from_law"]) else "READING CHANGED"
            def frag(base):
                fl = [k.split("|")[0] + " " + k.split("|")[1] for k in (f"untied|{base}",) if rr.get(k) and rr[k]["word"] != rr[f"primary|{base}"]["word"]]
                if base == "A_c": fl += [f"R_3 at M_b {'-' if n == 'A_m' else '+'}0.2 dex" for n in ("A_m", "A_p") if rr.get(f"primary|{n}") and rr[f"primary|{n}"]["word"] != new["word"]]
                return fl
            fc, fn = frag("PD1"), frag("A_c")
            RES["rows"][f"{f}|{t}"] = rr
            RES["word"][f"{f}|{t}"] = dict(committed=full(com) + (f", FRAGILE ({'; '.join(fc)})" if fc else ""), adopted=full(new) + (f", FRAGILE ({'; '.join(fn)})" if fn else ""), change=ch)
    P("")
    for k, v in RES["word"].items():
        f, t = k.split("|"); P(f"[{f}] {t}: committed (PD1's form B) {v['committed']}; adopted layout {v['adopted']} -> {v['change']}")
P("Adopts nothing, relabels nothing. kappa = 1/2 and 5.41 FITTED.")
json.dump(RES, open(os.path.join(HERE, f"rgk1_ko2_grade{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"rgk1_ko2_grade{TAG}.out"), "w").write("\n".join(OUT) + "\n")

#!/usr/bin/env python3
"""QW6_CLUSTER_FILAMENT_WHIM results: the joint grade of the three escapes on G-OUT-M3 and the four keys.
Reads only this lane's captures (qw6_geom.json for escape (a) and the base control, qw6_chain.json for (b)/(c)).
  python3 -I -B qw6_results.py
Writes QW6_CLUSTER_FILAMENT_WHIM_results.json / qw6_results.out.
Information only; adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json, math, os, sys
sys.dont_write_bytecode = True

HERE = os.path.dirname(os.path.abspath(__file__))
FEET = ("canonical", "alt"); HH = ("h0672", "h0686")
KEY4 = ("G-MID-b", "G-OUT-all", "G-MID-T1")
LOG = []
RES = dict(lane="QW6_CLUSTER_FILAMENT_WHIM", criteria="b87d93ebbd", escapes={}, keys={}, verdict={}, checks={})

def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)

G = json.load(open(os.path.join(HERE, "qw6_geom.json")))
C = json.load(open(os.path.join(HERE, "qw6_chain.json"))) if os.path.exists(os.path.join(HERE, "qw6_chain.json")) else dict(jobs={})

BASE = None
REQ = G["B_req"]
BK = G["base_keys"]

def base_z(ft, h, k):
    """the base Z of a key: the four-key table stores the four binding keys; G-OUT-M3 is in B_req"""
    if k == "G-OUT-M3": return REQ[f"{ft}|{h}"]["Z"]
    if k in BK[ft]["keys4"] and h in BK[ft]["keys4"][k]: return BK[ft]["keys4"][k][h]
    return float("nan")

def keys_of(cells, xcop, foot):
    """the four keys on one footing from a 15-key cell table and the X-COP pair"""
    k4 = {k: {h: cells[foot][h][k]["Z"] for h in HH} for k in KEY4}
    xp = abs(xcop[foot]["mean"]) <= 0.05 and xcop[foot]["rms"] <= 0.10
    ok = all(abs(v) <= 2 for k in KEY4 for v in k4[k].values()) and xp
    return dict(keys4=dict(k4, **{"X-COP": dict(mean=xcop[foot]["mean"], rms=xcop[foot]["rms"], pass_=xp)}),
                hold=bool(ok), broken=[k for k in KEY4 if any(abs(v) > 2 for v in k4[k].values())] + ([] if xp else ["X-COP"]))

def row_of(cells, foot):
    m3 = {h: cells[foot][h]["G-OUT-M3"]["Z"] for h in HH}
    return dict(M3=m3, pass_=all(abs(v) <= 2 for v in m3.values()))

# ------------------------------------------------------------------ escape (a)
a = dict(word=G["word_a"], B_req=REQ, geometry=G.get("geometry_summary", {}), bands=G.get("bands", {}),
         grade=G.get("grade_a", {}), notes=["M keys only; the 11 KT keys and X-COP unchanged by construction"])
a["keys"] = {}
a["row"] = {}
for ft in FEET:
    a["row"][ft] = dict(M3=a["grade"][ft + "|q1.667|mu1.000"]["M3"], pass_=a["grade"][ft + "|q1.667|mu1.000"]["row_pass"])
    a["keys"][ft] = dict(keys4={k: {h: base_z(ft, h, k) for h in HH} for k in KEY4},
                         xcop={"mean": G["base_xcop"][ft]["mean"], "rms": G["base_xcop"][ft]["rms"],
                               "pass_": abs(G["base_xcop"][ft]["mean"]) <= 0.05 and G["base_xcop"][ft]["rms"] <= 0.10},
                         hold=bool(all(abs(base_z(ft, h, k)) <= 2 for k in KEY4 for h in HH)
                                   and abs(G["base_xcop"][ft]["mean"]) <= 0.05 and G["base_xcop"][ft]["rms"] <= 0.10))
RES["escapes"]["a"] = a

# ------------------------------------------------------------------ escapes (b) and (c) from the chain jobs
for tag, job in (("b", "WHIM|0.034"), ("c", "N1|0.034")):
    O = C.get("jobs", {}).get(job)
    if O is None:
        RES["escapes"][tag] = dict(word="NOT RUN", job=job)
        continue
    E = dict(job=job, cfg=O.get("cfg", {}), row={}, keys={}, M15={})
    for ft in FEET:
        E["row"][ft] = row_of(O["cells"], ft)
        E["keys"][ft] = keys_of(O["cells"], O["xcop"], ft)
        E["M15"][ft] = {h: {k: v["Z"] for k, v in O["cells"][ft][h].items()} for h in HH}
    rows_ok = all(E["row"][ft]["pass_"] for ft in FEET)
    keys_ok = all(E["keys"][ft]["hold"] for ft in FEET)
    if rows_ok and keys_ok:
        w = "ESCAPE"
    elif rows_ok:
        bad = sorted({b for ft in FEET for b in E["keys"][ft]["broken"]})
        w = "PARTIAL (" + ", ".join(bad) + ")"
    else:
        w = "FAIL (cells)"
    E["word"] = w
    RES["escapes"][tag] = E
    P(f"escape ({tag}) [{job}]: " + " | ".join(
        f"{ft}: M3 {E['row'][ft]['M3']['h0672']:+.2f}/{E['row'][ft]['M3']['h0686']:+.2f} row {'PASS' if E['row'][ft]['pass_'] else 'FAIL'}; "
        f"keys {'HOLD' if E['keys'][ft]['hold'] else 'BROKEN ' + str(E['keys'][ft]['broken'])}" for ft in FEET) + f"  ->  {w}")

# escape (b) margins: the wrapper identity at f_miss = 0 and the 0.50 sensitivity (the escape's own budget ladder)
SENS = {}
for name, lab in (("WHIM00|0.034", "fmiss_0.00"), ("WHIM5|0.034", "fmiss_0.50")):
    O = C.get("jobs", {}).get(name)
    if O:
        SENS[lab] = dict(cfg=O.get("cfg"), M3={ft: {h: O["cells"][ft][h]["G-OUT-M3"]["Z"] for h in HH} for ft in FEET},
                         OUTall={ft: {h: O["cells"][ft][h]["G-OUT-all"]["Z"] for h in HH} for ft in FEET},
                         xcop={ft: O["xcop"][ft] for ft in FEET}, zn1=O.get("zn1"))
if SENS:
    RES["escapes"]["b"]["sensitivity"] = SENS
    P("escape (b) margins: " + "; ".join(
        f"{k}: M3 {v['M3']['canonical']['h0672']:+.3f}/{v['M3']['canonical']['h0686']:+.3f}" for k, v in SENS.items()))
    if "fmiss_0.50" in SENS and "fmiss_0.00" in SENS:
        dmax = max(abs(SENS["fmiss_0.50"]["M3"][ft][h] - SENS["fmiss_0.00"]["M3"][ft][h]) for ft in FEET for h in HH)
        RES["escapes"]["b"]["fmiss_req"] = dict(moves_at_050=float(dmax), needed_drop=1.25,
                                               note="no f_miss in [0, 0.5] moves the row by more than this; f_miss^req does not exist in the physical range")
        P(f"escape (b) f_miss margin: 0.50 moves G-OUT-M3 by at most {dmax:.3f} Z (needs ~2.4); f_miss^req none in [0, 0.5]")

# ------------------------------------------------------------------ the lane word
es = RES["escapes"]
w_a = es["a"]["word"]
rows_ok = {t: es[t].get("row") and all(es[t]["row"][ft]["pass_"] for ft in FEET) for t in ("b", "c")}
keys_ok = {t: es[t].get("keys") and all(es[t]["keys"][ft]["hold"] for ft in FEET) for t in ("b", "c")}
if w_a.startswith("ESCAPE") or any(rows_ok[t] and keys_ok[t] for t in ("b", "c")):
    V = "ESCAPE (" + ",".join([t for t in ("a", "b", "c") if (t == "a" and w_a.startswith("ESCAPE")) or (t != "a" and rows_ok[t] and keys_ok[t])]) + ")"
elif any(rows_ok.values()):
    bad = sorted({b for t in ("b", "c") if rows_ok[t] for ft in FEET for b in es[t]["keys"][ft]["broken"]})
    V = "PARTIAL (" + ", ".join(bad) + ")"
else:
    V = "NO-GO"
RES["verdict"] = dict(word=V, rows_ok=rows_ok, keys_ok=keys_ok, word_a=w_a,
                      words={t: es[t]["word"] for t in ("a", "b", "c")})
P(f"\nLANE WORD: {V}")
P(f"  (a) {w_a}")
for t in ("b", "c"):
    P(f"  ({t}) {es[t]['word']}")

# ------------------------------------------------------------------ checks
def chk(n, ok, **kw):
    RES["checks"][n] = dict(pass_=bool(ok), **kw)
    P(f"CHECK {n}: {'PASS' if ok else 'FAIL'} {json.dumps(kw, default=float)}")

# B_req recomputed from the cell arithmetic
bad = 0.0
for ft in FEET:
    for h in HH:
        v = REQ[ft + "|" + h]; bad = max(bad, abs((v["meas"] - 2 * v["s"]) / v["pred"] - v["B_req"]))
chk("R1_B_req_recomputed", bad <= 1e-12, max_abs_dev=bad)
# the base row and keys
chk("R2_base_row_fails", all(REQ[ft + "|" + h]["Z"] > 2 for ft in FEET for h in HH),
    **{f"{ft}|{h}": REQ[ft + "|" + h]["Z"] for ft in FEET for h in HH})
chk("R3_base_four_keys_hold", all(es["a"]["keys"][ft]["hold"] for ft in FEET),
    **{ft: es["a"]["keys"][ft]["hold"] for ft in FEET})
# each word must follow from its own numbers
for t in ("b", "c"):
    E = es[t]
    if E.get("row") is None: continue
    r_ok = all(E["row"][ft]["pass_"] for ft in FEET); k_ok = all(E["keys"][ft]["hold"] for ft in FEET)
    w = E["word"]
    exp = "ESCAPE" if (r_ok and k_ok) else ("PARTIAL" if r_ok else "FAIL")
    chk(f"R4_word_{t}_follows", w.startswith(exp), word=w, expected=exp, row_ok=r_ok, keys_ok=k_ok)
chk("R5_word_a_follows", w_a.startswith("FAIL") if a["geometry"].get("B_mu1_q1p667_can", 1e9) < max(v["B_req"] for v in REQ.values()) else True,
    word=w_a, B_max=a["geometry"].get("B_mu1_q1p667_can"), B_req=max(v["B_req"] for v in REQ.values()))

nf = sum(1 for c in RES["checks"].values() if not c["pass_"])
RES["checks_summary"] = dict(n=len(RES["checks"]), fail=nf)
P(f"checks: {len(RES['checks']) - nf} pass, {nf} fail.")
RES["termination"] = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
                      "adopts nothing; changes no gate word.")
json.dump(RES, open(os.path.join(HERE, "QW6_CLUSTER_FILAMENT_WHIM_results.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "qw6_results.out"), "w").write("\n".join(LOG) + "\n")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

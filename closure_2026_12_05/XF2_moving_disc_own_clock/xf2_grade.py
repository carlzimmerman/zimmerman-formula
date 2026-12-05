#!/usr/bin/env python3
"""XF2 grader (FROZEN_CRITERIA.md e301144cbb sections 3-6, 9, 10; DEPARTURES.md D1-D4): words per cell, controls,
twins, the point-mass and HM comparisons, clause (4), hand estimates.

  python3 -B xf2_grade.py   -> xf2.out, xf2.json, xf2_fstar.json (the graded f* table read by xf2_fcg.py)
POST HOC, information only: changes no row or gate word and adopts nothing. kappa = 1/2 and 5.41 FITTED.
Footings never pooled. Rule 6 and P9 stay ADOPTED.
"""
import os, sys, json, math
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); PARTS = os.path.join(HERE, "work", "parts")
C = json.load(open(os.path.join(HERE, "xf2_cells.json"))); FOOTS = ("canonical", "alt")
KEYS = ["1RA", "3RA", "10RA", "30RA", "5Rd"]
KEEP = ("M1e+10_w250", "M1e+09_w150", "M1e+11_w430", "M1e+09_w90", "M1e+08_w90")   # D6 / D7 grid cut
L = []; RES = dict(criteria="e301144cbb", departures=["D1", "D2", "D3", "D4", "D5", "D6", "D7"], note="POST HOC, information only; changes no row or gate word; adopts nothing")
def P(s=""): print(s, flush=True); L.append(str(s))
P("XF2 grade. POST HOC, information only: changes no row or gate word and adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled.")

RET, LOST, CONV, STEADY, TWINLINE, FLAGLINE, KFAIL, ATTR = 0.80, 0.20, 0.10, 0.05, 0.05, 0.01, 0.01, 0.10
MISSING = []; STALLED = []


def load(tag):
    p = os.path.join(PARTS, tag, "done.json"); stalled = False
    if not os.path.exists(p):
        pe = os.path.join(PARTS, tag, "error.json"); ck = os.path.join(PARTS, tag, "state.npz")
        if (os.path.exists(pe) or tag.endswith("_LEGNEG")) and os.path.exists(ck):   # D8 runaway; a T3 run stopped by hand after its time step collapsed (2.9e-5 at t 1.2) counts the same
            z = np.load(ck, allow_pickle=True); ts_ = json.loads(str(z["ts"])); a_ = dict(zip(*[iter(sys.argv[1:])] * 2)) if False else {}
            d = dict(ts=ts_, par=dict(tend=float(ts_[-1]["t"])), kernel=dict(n=0, fail=0), steps=None, wall_s=0.0, peak_rss_mb=0.0, static=dict(core_Qk=float("nan"), Q_static={}), stalled=True, nonfinite=True)
            stalled = True
        else:
            MISSING.append(tag); return None
    else:
        d = json.load(open(p))
    stalled = stalled or bool(d.get("stalled", False))
    ts = d["ts"]; t = np.array([x["t"] for x in ts]); F = np.array([x["f"] for x in ts])
    fs = np.array([x.get("fs", [np.nan] * 5) for x in ts]); fq = np.array([x.get("fq", [np.nan] * 5) for x in ts])
    te = float(d["par"]["tend"])
    def at(tt, A=F):
        return np.array([np.interp(tt, t, A[:, k]) for k in range(A.shape[1])])
    out = dict(tag=tag, d=d, t=t, F=F, tend=te, end=F[-1], at=at, fs_end=fs[-1], fq_end=fq[-1], fs=fs, fq=fq,
               f08=at(0.8 * te), flag_max=float(max(x["flag_frac"] for x in ts)), max_speed=float(max(x["max_speed"] for x in ts)),
               l1=np.array([x["l1"] for x in ts]), kernel=d["kernel"], steps=d["steps"], wall=d["wall_s"], rss=d["peak_rss_mb"])
    k = d["kernel"]; out["kfail_frac"] = (k["fail"] / k["n"]) if k.get("n") else 0.0
    out["stalled"] = stalled
    if stalled: STALLED.append(tag)
    sn = sorted(f for f in os.listdir(os.path.join(PARTS, tag)) if f.startswith("snap_"))
    if sn:
        z = np.load(os.path.join(PARTS, tag, sn[-1]), allow_pickle=True); out["inplane"] = json.loads(str(z["inplane"]))
    return out


def word(f):
    return "RETAINED" if f >= RET else ("LOST" if f <= LOST else "PARTIAL")


# ------------------------------------------------------------------ C1 at rest (KA2, T1)
P("\n=== C1 / KA2 / T1: the H start at rest (no wind), per mass and footing ===")
C1 = {}
for f in FOOTS:
    for m, k in C["nearest_025"].items():
        if k not in KEEP: continue                                     # D7: masses of the kept cells only
        r = load(f"{k}_{f}_H_A_NOWIND")
        if r is None: continue
        dev = float(np.max(np.abs(r["F"] - 1))); l1d = float(np.max(np.abs(r["l1"] - r["l1"][0])))
        ok = dev <= 0.02 and l1d <= 1e-2 and r["flag_max"] <= FLAGLINE and r["kfail_frac"] <= KFAIL
        t1 = all(word(x) == "RETAINED" for x in r["F"][-1])
        C1[f"{f}|{m}"] = dict(cell=k, max_abs_f_minus_1=dev, l1_drift=l1d, l1_start=float(r["l1"][0]), flag_max=r["flag_max"], kfail=r["kfail_frac"], ok=bool(ok), T1_retained=bool(t1))
        P(f"  [{f}] M_b {m} ({k}): max |f - 1| over the run {dev:.2e} (line 0.02), l = 1 drift {l1d:.2e} (start {r['l1'][0]:.3f}; line 1e-2), flags {r['flag_max']:.1e}, "
          f"kernel fails {r['kfail_frac']:.1e} -> C1 {'PASS' if ok else 'FAIL'}; T1 {'RETAINED at every readout' if t1 else 'NOT RETAINED'}")
RES["C1"] = C1
KA2 = {f: C1.get(f"{f}|1e+10", {}).get("ok") for f in FOOTS}
P(f"  KA2 (C1 at M_b 1e10): canonical {KA2['canonical']}, alt {KA2['alt']}")
T1 = all(v["T1_retained"] for v in C1.values()) and len(C1) == 8

# ------------------------------------------------------------------ cells
P("\n=== cells: H (standing clock) graded, U (attractor test), C2 twin subtracted, grids A and B ===")
CELLS = {f: {} for f in FOOTS}
for f in FOOTS:
    for k, c in [(x, y) for x, y in C["cells"][f].items() if x in KEEP]:
        HA, HB, UA, TW = (load(f"{k}_{f}_{s}") for s in ("H_A", "H_B", "U_A", "U_A_NOGRAV"))        # D5: no U on grid B
        mass = f"{c['M_b']:g}"; c1 = C1.get(f"{f}|{mass}", {}).get("ok", False)
        if None in (HA, HB, UA, TW):
            CELLS[f][k] = dict(gpar=c["gpar"], word="NOT RUN"); continue
        tw = TW["end"]
        fA = HA["end"] - tw; fB = HB["end"] - tw; fUA = UA["end"] - tw
        per = {}
        for i, key in enumerate(KEYS):
            reasons = []
            if not c1: reasons.append("C1")
            if abs(tw[i]) > TWINLINE: reasons.append("C2")
            if max(HA["flag_max"], HB["flag_max"]) > FLAGLINE: reasons.append("C3")
            if max(HA["kfail_frac"], HB["kfail_frac"]) > KFAIL: reasons.append("C4")
            if HA["stalled"] or HB["stalled"]: reasons.append("C3 runaway")
            stA = abs(HA["end"][i] - HA["f08"][i]); stB = abs(HB["end"][i] - HB["f08"][i])
            wA, wB = word(fA[i]), word(fB[i])
            if reasons: w = "NOT DECIDED (ARTEFACT: " + ",".join(reasons) + ")"
            elif max(stA, stB) > STEADY: w = "NOT DECIDED (NOT STEADY)"
            elif wA != wB or abs(fA[i] - fB[i]) > CONV: w = "NOT DECIDED (CONVERGENCE)"
            else: w = wA
            att = "ATTRACTOR" if abs(HA["end"][i] - UA["end"][i]) <= ATTR else "START-DEPENDENT"
            per[key] = dict(fA=float(fA[i]), fB=float(fB[i]), f_raw_A=float(HA["end"][i]), twin=float(tw[i]), steadyA=float(stA), steadyB=float(stB),
                            wordA=wA, wordB=wB, word=w, f_U_A=float(fUA[i]), attractor=att, fs_A=float(HA["fs_end"][i]), fq_A=float(HA["fq_end"][i]),
                            inplane_A=float(HA.get("inplane", {}).get(key, np.nan)))
        tcr = c["t_cross"]; fcr = HA["at"](min(tcr, HA["tend"]))
        f5 = HA["F"][:, 4]; ib = np.where(f5 < 0.5)[0]; tstrip = float(HA["t"][ib[0]]) if len(ib) else None
        # core-removed bracket: the static core's share of Q_static (D1 core) is subtracted from f
        CELLS[f][k] = dict(gpar=c["gpar"], M_b=c["M_b"], w=c["w_kms"], R_A_kpc=c["R_A_kpc"], r5_over_RA=c["r_read"]["5Rd"], per=per, word=per["5Rd"]["word"],
                           t_end=HA["tend"], t_cross=tcr, t_cross_Gyr=c["t_cross_Gyr"], f_at_tcross=fcr.tolist(), t_strip_5Rd=tstrip,
                           flags=dict(HA=HA["flag_max"], HB=HB["flag_max"]), max_speed=HA["max_speed"], kfail=[HA["kfail_frac"], HB["kfail_frac"]],
                           clips=[HA["kernel"].get("clip", 0), HB["kernel"].get("clip", 0)], wall=[HA["wall"], HB["wall"], UA["wall"], TW["wall"]],
                           static_core_Qk=HA["d"]["static"]["core_Qk"], Q_static=HA["d"]["static"]["Q_static"])
        Qs = HA["d"]["static"]["Q_static"]; core = HA["d"]["static"]["core_Qk"]
        CELLS[f][k]["core_removed_fA"] = {key: None for key in KEYS} if HA["stalled"] else {key: float((HA["end"][i] * Qs[key] - core) / (Qs[key] - core) - tw[i]) if Qs[key] - core > 0 else None for i, key in enumerate(KEYS)}
RES["cells"] = CELLS

for f in FOOTS:
    P(f"\n[{f}] per cell (H start; f* = f_H - f_twin at t_end; grid A / B; U-start f; words)")
    for k, v in sorted(CELLS[f].items(), key=lambda kv: kv[1]["gpar"]):
        if "per" not in v: P(f"  {k}: {v['word']}"); continue
        P(f"  {k:12s} gpar {v['gpar']:.3f} R_A {v['R_A_kpc']:.2f} kpc 5R_d = {v['r5_over_RA']:.2f} R_A  WORD(5R_d): {v['word']}")
        for key in KEYS:
            x = v["per"][key]
            P(f"      {key:5s} f*_A {x['fA']:+.3f} f*_B {x['fB']:+.3f} (raw A {x['f_raw_A']:+.3f}; twin {x['twin']:+.4f}; phantom part {x['fs_A']:+.3f}, host part {x['fq_A']:+.3f}; "
              f"in-plane {x['inplane_A']:+.3f}) steady chg A {x['steadyA']:.3f} B {x['steadyB']:.3f}; U {x['f_U_A']:+.3f} -> {x['attractor']}; word {x['word']}")
        P(f"      t_end {v['t_end']:.0f}, t_cross {v['t_cross']:.0f} ({v['t_cross_Gyr']:.2f} Gyr); f at t_cross {np.round(v['f_at_tcross'], 3).tolist()}; t_strip(5R_d, f < 0.5) {v['t_strip_5Rd']}; "
              f"flags A {v['flags']['HA']:.1e} B {v['flags']['HB']:.1e}; max speed {v['max_speed']:.2f} w; clips {v['clips']}; kernel fails {v['kfail']}; "
              f"core removed f*_A {dict((kk, None if vv is None else round(vv, 3)) for kk, vv in v['core_removed_fA'].items())}")

# ------------------------------------------------------------------ table
P("\n=== word per cell at r = 5 R_d (mass x speed), per footing, with gpar ===")
for f in FOOTS:
    P(f"[{f}]  M_b \\ w   " + "  ".join(f"{w:>34.0f}" for w in (90, 150, 250, 430)))
    for Mb in (1e8, 1e9, 1e10, 1e11, 2e11):
        row = []
        for w in (90, 150, 250, 430):
            k = f"M{Mb:.0e}_w{w:.0f}"
            v = CELLS[f].get(k)
            row.append(f"{'-':>34s}" if v is None else f"{(v['word'] + ' (' + format(v['gpar'], '.2f') + ', ' + format(v['per']['5Rd']['fA'] if 'per' in v else float('nan'), '+.2f') + ')'):>34s}")
        P(f"  {Mb:8.0e}  " + "  ".join(row))

# ------------------------------------------------------------------ twins, comparisons
P("\n=== twins ===")
T2 = {}
for f in FOOTS:
    r = load(f"T2_{f}_H_A")
    if r: T2[f] = dict(f_5Rd=float(r["end"][4]), word=word(r["end"][4]), all=r["end"].tolist(), steady=float(abs(r["end"][4] - r["f08"][4])), bites=bool(word(r["end"][4]) == "LOST"))
    P(f"  T2 [{f}] planted gpar 0.005 disc: f(5 R_d) {T2.get(f, {}).get('f_5Rd', float('nan')):+.3f} -> {T2.get(f, {}).get('word')} ({'BITES' if T2.get(f, {}).get('bites') else 'DOES NOT BITE'}); all readouts {np.round(T2.get(f, {}).get('all', []), 3).tolist()}")
T3 = {}
for k in ("M1e+10_w250", "M1e+11_w430"):
    r = load(f"{k}_canonical_H_A_LEGNEG"); base = CELLS["canonical"].get(k, {}).get("per")
    if r and base:
        tw = [base[key]["twin"] for key in KEYS]; fneg = r["end"] - np.array(tw)
        ch = {key: (word(fneg[i]), base[key]["wordA"]) for i, key in enumerate(KEYS)}
        T3[k] = dict(f_legneg=fneg.tolist(), words=ch, changed=any(a != b for a, b in ch.values()), stalled=r["stalled"], t_stop=float(r["t"][-1]))
        if r["stalled"]:
            T3[k]["changed"] = None                                    # a run that ran away before the front arrived is not judged on words
        P(f"  T3 {k} (Legendre sign flipped): f* {np.round(fneg, 3).tolist()} words {[a for a, b in ch.values()]} vs {[b for a, b in ch.values()]} -> {'CHANGES' if T3[k]['changed'] else 'no change'}")
T3_bites = any(v["changed"] is True for v in T3.values())
for k_, v_ in T3.items():
    if v_["stalled"]: P(f"  T3 {k_}: the wrong-sign run ran away at t {v_['t_stop']:.2f} (runaway, recorded; not judged on words)")
P(f"  T1 {'BITES (every at-rest run RETAINED at every readout)' if T1 else 'FAILS'}; T2 {'BITES' if all(v.get('bites') for v in T2.values()) and len(T2) == 2 else 'FAILS'}; T3 {'BITES' if T3_bites else 'DOES NOT BITE'}")
RES["twins"] = dict(T1=T1, T2=T2, T3=T3, T3_bites=T3_bites)

P("\n=== point-mass comparison (H start, grid A) and HM (XF1's moving-clock hedgehog), information ===")
PM = {}
for f in FOOTS:
    for m, k in C["nearest_025"].items():
        r = load(f"PM_{k}_{f}_H_A"); d = CELLS[f].get(k, {}).get("per")
        tw = np.array([d[key]["twin"] for key in KEYS]) if d else np.zeros(5)
        if r:
            PM[f"{f}|{k}"] = dict(point=(r["end"] - tw).tolist(), disc=[d[key]["fA"] for key in KEYS] if d else None, steady=(np.abs(r["end"] - r["f08"])).tolist())
            P(f"  [{f}] {k}: point mass f* {np.round(r['end'] - tw, 3).tolist()} vs disc {np.round(PM[f'{f}|{k}']['disc'], 3).tolist() if d else None} (readouts {KEYS})")
HM = {}
for f in FOOTS:
    for k in ("M1e+10_w250", "M1e+11_w430"):
        r = load(f"{k}_{f}_HM_A"); d = CELLS[f].get(k, {}).get("per")
        if r and d:
            tw = np.array([d[key]["twin"] for key in KEYS]); HM[f"{f}|{k}"] = dict(f=(r["end"] - tw).tolist(), H=[d[key]["fA"] for key in KEYS])
            P(f"  [{f}] {k}: HM f* {np.round(r['end'] - tw, 3).tolist()} vs H {np.round(HM[f'{f}|{k}']['H'], 3).tolist()}")
RES["point_mass"] = PM; RES["HM"] = HM

# ------------------------------------------------------------------ lane-level twin rule, clause (4), hand estimates
lane_artefact = not (T1 and all(v.get("bites") for v in T2.values()) and len(T2) == 2)
if lane_artefact:
    P("\nT1 or T2 did not bite: every word reads NOT DECIDED (ARTEFACT) (criteria section 6).")
    for f in FOOTS:
        for k in CELLS[f]:
            CELLS[f][k]["word_final"] = "NOT DECIDED (ARTEFACT: T1/T2)"
else:
    for f in FOOTS:
        for k in CELLS[f]:
            CELLS[f][k]["word_final"] = CELLS[f][k]["word"] + ("" if T3_bites else " (T3 did not bite: insensitive to the Legendre force)")
P("\n=== clause (4) of FCG1's PROPOSED convention: cells with 0.1 <= gpar <= 1, word at 5 R_d ===")
CL4 = {}
for f in FOOTS:
    ws = {k: v["word_final"] for k, v in CELLS[f].items() if 0.1 <= v["gpar"] <= 1.0}
    base = [w.split(" (T3")[0] for w in ws.values()]
    if any(w.startswith("NOT DECIDED") or w == "NOT RUN" for w in base): r_ = "not decided"
    elif all(w == "RETAINED" for w in base): r_ = "produced by the action in this regime"
    elif all(w == "LOST" for w in base): r_ = "not produced"
    else: r_ = "partly produced"
    CL4[f] = dict(cells=ws, reading=r_); P(f"  [{f}] {ws} -> {r_}")
RES["clause4"] = CL4

P("\n=== hand estimates (frozen) ===")
def hm(cond): return "HIT" if cond else "MISS"
dec = [v["word"] for f in FOOTS for v in CELLS[f].values() if "per" in v and v["gpar"] < 0.5 and not v["word"].startswith("NOT DECIDED")]
he1 = ("HIT on the decided cells (" + str(len(dec)) + "), not markable on the NOT DECIDED ones") if dec and all(w == "LOST" for w in dec) else "MISS"
he2 = "NOT MARKABLE (no cell with gpar >= 1 after D6)"; he3 = "NOT MARKABLE (point-mass runs dropped, D9)"
he4 = "HIT" if all(v["per"]["5Rd"]["f_U_A"] <= 0.05 for f in FOOTS for v in CELLS[f].values() if "per" in v) else "MISS"
P(f"  HE1 (gpar < 0.5 -> LOST at 5 R_d): {he1}; HE2: {he2}; HE3: {he3}; HE4 (U builds <= 0.05 at 5 R_d): {he4}; HE5: see xf2_fcg.out")
RES["HE"] = dict(HE1=he1, HE2=he2, HE3=he3, HE4=he4)
RES["missing_runs"] = MISSING; RES["stalled_runs"] = STALLED
P(f"runaway / stalled runs (D7, D8): {STALLED if STALLED else 'none'}")
P(f"\nmissing runs: {MISSING if MISSING else 'none'}")
tot_wall = 0.0
for dname in os.listdir(PARTS):
    p = os.path.join(PARTS, dname, "done.json")
    if os.path.exists(p): tot_wall += json.load(open(p))["wall_s"]
RES["total_run_wall_s"] = tot_wall
P(f"compute: sum of run wall times {tot_wall / 3600:.2f} process-hours over {len([d for d in os.listdir(PARTS) if os.path.exists(os.path.join(PARTS, d, 'done.json'))])} finished runs")
P("POST HOC, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
json.dump(RES, open(os.path.join(HERE, "xf2.json"), "w"), indent=1, default=float)
FST = {f: {k: dict(gpar=v["gpar"], fA={key: v["per"][key]["fA"] for key in KEYS}, core_removed=v["core_removed_fA"], word=v["word_final"]) for k, v in CELLS[f].items() if "per" in v} for f in FOOTS}
json.dump(FST, open(os.path.join(HERE, "xf2_fstar.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "xf2.out"), "w").write("\n".join(L) + "\n")

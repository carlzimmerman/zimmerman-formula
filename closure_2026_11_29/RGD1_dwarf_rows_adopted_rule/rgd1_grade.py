#!/usr/bin/env python3
"""RGD1 grader (criteria 347f021a1c): reads runs/rgd1_run_*.json and RB2's rb2.json (read-only) and writes the lane words.
    python3 -I -B rgd1_grade.py            -> rgd1.out / rgd1.json        (graded run ON, brackets HM HP DM DP)
    python3 -I -B rgd1_grade.py --mutate   -> rgd1_MUTATE.out / .json     (the wrong twin's run MUTATE in place of ON)
KA0: run OFF must reproduce rb2.json (numbers 1e-10, words exactly). RKA1 / RKA2 must pass in the graded run.
If a known answer fails, no word is printed. Adopts nothing, relabels nothing. kappa = 1/2 and 5.41 FITTED."""
import os, sys, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = "--mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""
FOOTS = ("canonical", "alt"); LN10 = math.log(10.0); TOL = 1e-10
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
def rel(p): return os.path.relpath(p, REPO)
REFP = os.path.join(REPO, "closure_2026_11_09", "RB2_form_b_hosted_rows", "rb2.json"); REF = json.load(open(REFP))
def run(name): return json.load(open(os.path.join(HERE, "runs", f"rgd1_run_{name}.json")))
R = {n: run(n) for n in ("OFF", "ON", "A_ONLY", "B_ONLY", "HM", "HP", "DM", "DP", "C6", "MUTATE")}
GR = R["MUTATE"] if MUT else R["ON"]
P(f"RGD1 grade{' (WRONG TWIN: run MUTATE graded in place of ON)' if MUT else ''}. Reference: {rel(REFP)}. Footings never pooled.")

# ------------------------------------------------------------------ KA0: OFF reproduces rb2.json
DIFF = {"n_num": 0, "n_word": 0, "max_abs": 0.0, "bad": []}
def cmp(a, b, path):
    if isinstance(a, dict):
        for k in a:
            if k not in b: DIFF["bad"].append(path + "/" + k + " missing"); continue
            cmp(a[k], b[k], path + "/" + k)
    elif isinstance(a, list):
        if not isinstance(b, list) or len(a) != len(b): DIFF["bad"].append(path + " list length"); return
        for i, (x, y) in enumerate(zip(a, b)): cmp(x, y, f"{path}[{i}]")
    elif isinstance(a, bool) or isinstance(a, str) or a is None:
        DIFF["n_word"] += 1
        if a != b: DIFF["bad"].append(f"{path}: {a!r} != {b!r}")
    else:
        DIFF["n_num"] += 1
        if not isinstance(b, (int, float)) or isinstance(b, bool): DIFF["bad"].append(f"{path}: type"); return
        d = abs(float(a) - float(b)); DIFF["max_abs"] = max(DIFF["max_abs"], d)
        if d > TOL * max(1.0, abs(float(a))): DIFF["bad"].append(f"{path}: {a} != {b}")
cmp(REF["footings"], R["OFF"]["footings"], "footings"); cmp(REF["class_labels"], R["OFF"]["class_labels"], "class_labels")
cmp(REF["lane_label"], R["OFF"]["lane_label"], "lane_label"); cmp(REF["against_B"], R["OFF"]["against_B"], "against_B")
KA0 = not DIFF["bad"]
P(f"KA0 {'PASS' if KA0 else 'FAIL'}  run OFF against rb2.json: {DIFF['n_num']:,} numbers (max |d| {DIFF['max_abs']:.1e}, line {TOL:g} relative) and "
  f"{DIFF['n_word']:,} words / flags compared; mismatches {len(DIFF['bad'])}" + (": " + "; ".join(DIFF["bad"][:8]) if DIFF["bad"] else ""))
rk = GR["RKA"]; RKA1, RKA2 = rk["RKA1"]["ok"], rk["RKA2"]["ok"]
P(f"RKA1 {'PASS' if RKA1 else 'FAIL'}  layout in the graded run: R_3 / R_fold of the MW at log M_b 10.825 " +
  "; ".join(f"{f[:3]} {v[0]:.2f} / {v[1]:.2f} kpc" for f, v in rk["RKA1"]["R3"].items()) + f"; mass ratios vs RSC1's KA2 max dev {rk['RKA1']['ka2_dev']:.4f}")
P(f"RKA2 {'PASS' if RKA2 else 'FAIL'}  junction in the graded run: " + "; ".join(f"{f[:3]} continuity {v['cont_rel']:.1e}, turnaround {v['ta_rel']:.1e}, R_3 -> inf {v['uncut_abs']:.1e} / {v['cut_rel']:.1e}" for f, v in rk["RKA2"]["rows"].items()))
KA_OK = KA0 and RKA1 and RKA2 and all(GR["checks"][k]["ok"] for k in ("KA1", "KA2", "KA3", "KA4", "KA5", "KA6"))
RES = dict(lane="RGD1", twin=MUT, KA=dict(KA0=dict(ok=KA0, n_num=DIFF["n_num"], n_word=DIFF["n_word"], max_abs=DIFF["max_abs"], bad=DIFF["bad"][:50]),
           RKA1=RKA1, RKA2=RKA2, rb2_KAs={k: GR["checks"][k]["ok"] for k in ("KA1", "KA2", "KA3", "KA4", "KA5", "KA6")}, ok=KA_OK),
           note="Adopts nothing, relabels nothing. kappa = 1/2 and 5.41 FITTED.")
def finish():
    json.dump(RES, open(os.path.join(HERE, f"rgd1{TAG}.json"), "w"), indent=1)
    open(os.path.join(HERE, f"rgd1{TAG}.out"), "w").write("\n".join(OUT) + "\n")
if not KA_OK:
    P("A known answer fails: no word is printed."); P("Adopts nothing, relabels nothing. kappa = 1/2 and 5.41 FITTED."); finish(); sys.exit(0)

# ------------------------------------------------------------------ labels per row
ROWCLS = {35: ("MW ultra-faint", "bright M31"), 37: ("Coma UDGs", "MW classical")}
ROW36 = ("NGC 147", "IC 1613")
def labels(rr, f):
    """row -> {label name: value} on footing f."""
    F = rr["footings"][f]; out = {}
    for n, cl in ROWCLS.items():
        d = {f"class {c}": rr["class_labels"][c][f] for c in cl}
        for p in F["per_system"]:
            if p["cls"] in cl: d[f"{p['name']} LOW/reach"] = (p["LOW"], p.get("reach"))
        if "Coma UDGs" in cl:
            for g in F["coma"]["per_galaxy"]: d[f"Coma {g['name']} LOW/reach"] = (g["LOW"], g.get("reach"))
        out[n] = d
    d = {}
    for p in F["per_system"]:
        if p["name"] in ROW36: d[f"{p['name']} LOW/reach"] = (p["LOW"], p.get("reach"))
    for nm in ("DF2", "DF4"): d[f"{nm} LOW/reach"] = (F["df"][nm]["LOW"], F["df"][nm]["reach"])
    out[36] = d
    return out
def others(rr, f):
    """labels outside rows 35 to 37: reported classes, other systems' LOW / reach, the lane label."""
    F = rr["footings"][f]; d = {f"class {c} (reported)": F["classes"][c]["labels"]["prim"] for c in ("M31 others", "LG field")}
    inrow = set(ROW36)
    for p in F["per_system"]:
        if p["cls"] not in ROWCLS[35] + ROWCLS[37] and p["name"] not in inrow: d[f"{p['name']} ({p['cls']}) LOW/reach"] = (p["LOW"], p.get("reach"))
    d["lane label"] = rr["lane_label"]; return d
def word(ref, new):
    ch = [f"{k}: {ref[k]} -> {new[k]}" for k in ref if new.get(k) != ref[k]]
    return ("LABELS UNCHANGED", []) if not ch else ("A LABEL CHANGES", ch)
BR = ("HM", "HP", "DM", "DP")
WORDS = {}
P(""); P("=== LANE WORDS (graded run " + ("MUTATE" if MUT else "ON") + "; brackets HM HP DM DP) ===")
for n in (35, 36, 37):
    WORDS[n] = {}
    for f in FOOTS:
        L0 = labels(R["OFF"], f)[n]; w, ch = word(L0, labels(GR, f)[n])
        bw = {b: word(L0, labels(R[b], f)[n]) for b in BR}
        frag = [b for b in BR if bw[b][0] != w]
        WORDS[n][f] = dict(word=w + (", FRAGILE" if frag else ""), changes=ch, fragile_brackets=frag, bracket_words={b: bw[b][0] for b in BR},
                           bracket_changes={b: bw[b][1] for b in BR if bw[b][1]})
    P(f"Row {n}: canonical {WORDS[n]['canonical']['word']} | alt {WORDS[n]['alt']['word']}")
    for f in FOOTS:
        for c in WORDS[n][f]["changes"]: P(f"   [{f}] change: {c}")
        for b, cs in WORDS[n][f]["bracket_changes"].items():
            for c in cs: P(f"   [{f}] bracket {b}: {c}")
RES["words"] = WORDS
P(""); P("RB2's labels before (rb2.json) and after (run " + ("MUTATE" if MUT else "ON") + "), graded classes:")
for c in ("MW ultra-faint", "bright M31", "Coma UDGs", "MW classical"):
    P(f"  {c:15s} before: {REF['class_labels'][c]['canonical']} / {REF['class_labels'][c]['alt']} | after: {GR['class_labels'][c]['canonical']} / {GR['class_labels'][c]['alt']}")
P(f"  lane label before: {REF['lane_label']} | after: {GR['lane_label']}")
oth = {}
for rn in ("ON",) + BR + ("A_ONLY", "B_ONLY", "C6"):
    oth[rn] = {f: word(others(R["OFF"], f), others(R[rn], f))[1] for f in FOOTS}
P("Labels outside rows 35 to 37 (reported, no word): " + "; ".join(f"{rn} [{f}] {', '.join(v) if v else 'none change'}" for rn in oth for f, v in oth[rn].items()))
RES["other_label_changes"] = oth
rep = {}
for rn in ("A_ONLY", "B_ONLY", "C6"):
    rep[rn] = {n: {f: word(labels(R["OFF"], f)[n], labels(R[rn], f)[n]) for f in FOOTS} for n in (35, 36, 37)}
    P(f"Reported run {rn}: " + "; ".join(f"row {n} {rep[rn][n]['canonical'][0]} / {rep[rn][n]['alt'][0]}" + ("".join(f" [{f}: {', '.join(rep[rn][n][f][1])}]" for f in FOOTS if rep[rn][n][f][1])) for n in (35, 36, 37)))
RES["reported_runs"] = rep

# ------------------------------------------------------------------ graded statistics: largest change beside their uncertainty
def stats(rr, f):
    F = rr["footings"][f]; s = {}
    for c in ("MW ultra-faint", "bright M31", "MW classical"):
        st = F["classes"][c]["stats"]["prim"]; s[f"{c} C2 median"] = (st["median"], (st["ci95"][1] - st["ci95"][0]) / 3.92, st["ci95"])
    cp = F["coma"]["post"]["prim"]["main"]["post"]; s["Coma UDGs main posterior median"] = (cp["median"], cp["sd"], cp["ci95"])
    for p in F["per_system"]:
        if p["LOW"]: s[f"{p['name']} strong-edge residual"] = (p["Delta"]["strong"], p.get("s_strong"), None)
    for nm in ("DF2", "DF4"): s[f"{nm} E_B (dex)"] = (F["df"][nm]["E_B"] / LN10, F["df"][nm]["e_B"] / LN10, None)
    return s
P(""); P("=== GRADED STATISTICS: OFF (= RB2) -> " + ("MUTATE" if MUT else "ON") + "; largest |change| over the graded run and the four brackets, beside the statistic's own uncertainty ===")
ST = {}
for f in FOOTS:
    s0 = stats(R["OFF"], f); s1 = stats(GR, f); sb = {b: stats(R[b], f) for b in BR}; ST[f] = {}
    for k in s0:
        if k not in s1: P(f"  [{f}] {k}: not LOW in the graded run"); continue
        dmax = max([abs(s1[k][0] - s0[k][0])] + [abs(sb[b][k][0] - s0[k][0]) for b in BR if k in sb[b]])
        ST[f][k] = dict(before=s0[k][0], after=s1[k][0], change=s1[k][0] - s0[k][0], max_abs_change_with_brackets=dmax, uncertainty=s0[k][1],
                        ci95_after=s1[k][2])
        P(f"  [{f}] {k:38s} {s0[k][0]:+.4f} -> {s1[k][0]:+.4f} (change {s1[k][0] - s0[k][0]:+.5f}; largest with brackets {dmax:.5f}) beside its uncertainty {s0[k][1]:.4f}"
          + (f"; 95 % interval after [{s1[k][2][0]:+.4f}, {s1[k][2][1]:+.4f}]" if s1[k][2] else ""))
    for k in s1:
        if k not in s0: P(f"  [{f}] {k}: LOW in the graded run, not in RB2: {s1[k][0]:+.4f} (s {s1[k][1]})")
RES["statistics"] = ST
# ------------------------------------------------------------------ systems that move most
P(""); P("Systems whose primary Delta moves most (graded run minus OFF, dex), with the host factor Q at today's distance and r_1/2 / own R_3:")
MOVE = {}
for f in FOOTS:
    a = {p["name"]: p for p in R["OFF"]["footings"][f]["per_system"]}; b = {p["name"]: p for p in GR["footings"][f]["per_system"]}
    mv = sorted(((b[n]["Delta"]["prim"] - a[n]["Delta"]["prim"], n) for n in a), key=lambda t: -abs(t[0]))
    MOVE[f] = [dict(name=n, cls=b[n]["cls"], dDelta_prim=d, dDelta_strong=b[n]["Delta"]["strong"] - a[n]["Delta"]["strong"],
                    Q_d=b[n]["rgd1"]["Q_d"], r12_over_R3=b[n]["rgd1"]["r12_over_R3"], d_kpc=b[n]["d_kpc"]) for d, n in mv[:8]]
    P(f"  [{f}] " + "; ".join(f"{m['name']} ({m['cls']}) {m['dDelta_prim']:+.4f} (strong {m['dDelta_strong']:+.4f}; Q {m['Q_d'] if m['Q_d'] is None else round(m['Q_d'], 4)}, d {m['d_kpc']:.0f} kpc, r12/R_3 {m['r12_over_R3']:.3f})" for m in MOVE[f]))
RES["movers"] = MOVE
# ------------------------------------------------------------------ the lead's numbers (RSC1), checked
P(""); P("The lead's numbers (RSC1), recomputed in the graded run:")
LEAD = {}
for f in FOOTS:
    F = GR["footings"][f]; hR3 = {}
    for p in F["per_system"]:
        if p["host"] in ("MW", "M31"): hR3[p["host"]] = p["rgd1"]["host_R3_kpc"]
    rowq = {}
    for n, cl in ((35, ROWCLS[35]), (37, ("MW classical",))):
        rowq[n] = max(abs(math.log10(p["rgd1"]["Q_d"])) for p in F["per_system"] if p["cls"] in cl and p["rgd1"]["Q_d"])
    q147 = [abs(math.log10(p["rgd1"]["Q_d"])) for p in F["per_system"] if p["name"] == "NGC 147"][0]
    df4 = F["df"]["DF4"]["rgd1"]; df2 = F["df"]["DF2"]["rgd1"]
    scan = max(abs(math.log10(s["Q"])) for s in R["ON"]["footings"][f]["df"]["DF4"]["rgd1"].get("scan_1052", [])) if "scan_1052" in R["ON"]["footings"][f]["df"]["DF4"]["rgd1"] else None
    own = {p["name"]: p["rgd1"]["r12_over_R3"] for p in R["OFF"]["footings"][f]["per_system"] if p["name"] in ("Antlia II", "Andromeda XIX", "Crater II", "Bootes III")}
    LEAD[f] = dict(host_R3=hR3, row35_max_dex=rowq[35], row37_MW_classical_max_dex=rowq[37], NGC147_dex=q147, DF4_Q_dex_at_1e11=math.log10(df4["Q_dproj"]),
                   DF2_Q_dex=math.log10(df2["Q_dproj"]), DF4_scan_max_dex=scan, own_r12_over_R3=own, host_1052_R3=df4["host_R3_kpc"])
    P(f"  [{f}] host R_3 MW {hR3.get('MW', float('nan')):.1f} kpc, M31 {hR3.get('M31', float('nan')):.1f} kpc, NGC 1052 (log M_b 11) {df4['host_R3_kpc']:.1f} kpc; "
      f"largest |log Q| at today's distance: row 35 {rowq[35]:.4f} dex, row 37 (MW classical) {rowq[37]:.4f}, NGC 147 {q147:.4f}; "
      f"DF4 at log M_b 11 {math.log10(df4['Q_dproj']):+.4f} dex, DF2 {math.log10(df2['Q_dproj']):+.4f}; DF4 over the scan 10.5 to 11.6: largest {scan if scan is None else round(scan, 4)} dex; "
      "own r_1/2 / R_3: " + ", ".join(f"{k} {v:.3f}" for k, v in own.items()))
RES["lead_numbers"] = LEAD
sc = {f: R["ON"]["footings"][f]["df"]["DF4"]["rgd1"].get("scan_1052") for f in FOOTS}
for f in FOOTS:
    if sc[f]: P(f"  [{f}] DF4 over NGC 1052's layout log M_b 10.5 to 11.6 (reported): " + "; ".join(f"{s['logMb']:.1f}: Q {s['Q']:.4f}, E_B {s['E_B_dex']:+.4f}, {s['reach']}" for s in sc[f]))
P(""); P("Adopts nothing, relabels nothing, changes no scorecard word. kappa = 1/2 and 5.41 FITTED.")
finish()

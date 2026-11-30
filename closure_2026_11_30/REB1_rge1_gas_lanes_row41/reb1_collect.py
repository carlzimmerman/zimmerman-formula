#!/usr/bin/env python3
"""REB1 collector (CRITERIA.md de2b605e3e; AMENDMENTS.md A1, A2): known answers, words, labels, row readings.
Reads runs/gas_*.json, runs/exr2_*/, runs/euc13_*/, reb1_euclid.json; RGE1's and the source lanes' committed files.
  python3 -I -B reb1_collect.py   -> reb1_result.json / reb1_result.out
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import os, sys, json, csv, math, filecmp
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
R = lambda *p: os.path.join(HERE, *p)
D12 = os.path.join(REPO, "closure_2026_11_12"); RGE1 = os.path.join(REPO, "closure_2026_11_29", "RGE1_euclid_lens_rows_adopted_rule")
EUC18R = os.path.join(REPO, "closure_2026_11_14", "EUC18_mask_mass_population_gate_reread", "runs")
FOOTS = ("canonical", "alt"); FAMS = ("B30", "B100", "G2")
OUT = []; RES = dict(lane="REB1", criteria="de2b605e3e", amendments=["A1", "A2"])
def P(s=""): print(s); OUT.append(s)
def jl(p): return json.load(open(p))
def lab(word, committed, bracket_words):
    flips = [k for k, w in bracket_words.items() if w != word]
    return ("READING UNCHANGED" if word == committed else "READING CHANGED") + (", FRAGILE" if flips else ", ROBUST"), flips

P("REB1 RESULT collector. Criteria de2b605e3e; amendments A1, A2.")
# =================================================================== Part A / C, ESZ1 and EUC21
LAB = {}; KA = {}
COMMITTED_Y = {"canonical": "ONLY A CUSP IS LEFT", "alt": "ONLY A CUSP IS LEFT"}
for lane in ("esz1", "euc21"):
    G = jl(R("runs", f"gas_{lane}.json")); L = G["law"]
    e = max(abs(L["fam"][k]["pred_min"] / v - 1.0) for k, v in L["committed_pred_min"].items())
    pl = all(L["per_lens"][k] == v for k, v in L["committed_per_lens"].items())
    wk = all(L["word"]["primary"][nm] == COMMITTED_Y[nm] for nm in FOOTS)
    KA[f"KA-G1 {lane}"] = dict(ok=bool(e <= 1e-9 and pl and wk), max_rel=e, per_lens_exact=pl, words=wk)
    P(f"  {'PASS' if KA[f'KA-G1 {lane}']['ok'] else 'FAIL'} KA-G1 {lane}: least predictions max rel {e:.1e} (1e-9); per-lens columns exact {pl}; committed words back {wk}")
    for part, pm, brm in (("A", "adopted", ("Mm", "Mp")), ("C", "memb_P", ("memb_F", "memb_S"))):
        LAB[(lane, part)] = {}
        for nm in FOOTS:
            A = G[pm]; w = A["word"]["primary"][nm]
            bw = {s: A["word"][s][nm] for s in A["word"] if s != "primary"}; bw.update({m: G[m]["word"]["primary"][nm] for m in brm})
            lb, fl = lab(w, COMMITTED_Y[nm], bw)
            LAB[(lane, part)][nm] = dict(word=w, label=lb, flips=fl, fam={f: (A["fam"][f"primary|{nm}|{f}"]["pred_min"], A["fam"][f"primary|{nm}|{f}"]["word"]) for f in FAMS},
                                         law={f: L["fam"][f"primary|{nm}|{f}"]["pred_min"] for f in FAMS}, body={f: A["body"][f"{nm}|{f}"] for f in FAMS},
                                         brackets={k: {f: (G[k]["fam"][f"primary|{nm}|{f}"]["pred_min"] if k in G else None) for f in FAMS} for k in brm})
# =================================================================== EXR1
COMMITTED_X1 = {"canonical": "EXCLUDED", "alt": "EXCLUDED"}
G = jl(R("runs", "gas_exr1.json")); L = G["law"]
e = max(L["ka_pred_maxrel"].values())
same = filecmp.cmp(R("runs", "exr1_law", "exr1_a1_results.json"), os.path.join(D12, "EXR1_wide_lens_xray_cusp", "exr1_a1_results.json"), shallow=False)
same_out = filecmp.cmp(R("runs", "exr1_law", "exr1_a1.out"), os.path.join(D12, "EXR1_wide_lens_xray_cusp", "exr1_a1.out"), shallow=False)
KA["KA-G2 exr1"] = dict(ok=bool(e <= 1e-9 and same), max_rel=e, a1_results_identical=same, a1_out_identical=same_out)
P(f"  {'PASS' if KA['KA-G2 exr1']['ok'] else 'FAIL'} KA-G2 EXR1: prediction arrays max rel {e:.1e} (1e-9); exr1_a1 results identical {same}, log identical {same_out}")
TAGS = ("Z = 0 (H and He only)", "Z = 0.3", "N_H = 1 x N_HI", "point source", "r_in = R_E over 2", "r_in = 1 kpc", "grade A only", "z_l <= 0.6 only")
for part, pm, brm in (("A", "adopted", ("Mm", "Mp")), ("C", "memb_P", ("memb_F", "memb_S"))):
    LAB[("exr1", part)] = {}
    for nm in FOOTS:
        rows = G[pm]["A1"]["rows"]; w = rows[f"primary|{nm}"]["word"]
        bw = {t: rows[f"{t}|{nm}"]["word"] for t in TAGS}; bw.update({m: G[m]["A1"]["rows"][f"primary|{nm}"]["word"] for m in brm})
        lb, fl = lab(w, COMMITTED_X1[nm], bw)
        LAB[("exr1", part)][nm] = dict(word=w, label=lb, flips=fl, pred=rows[f"primary|{nm}"]["pred_min"], law=L["A1"]["rows"][f"primary|{nm}"]["pred_min"],
                                       meas=rows[f"primary|{nm}"]["meas"], sigma=rows[f"primary|{nm}"]["sigma"], info=G[pm]["info"][nm],
                                       brackets={m: G[m]["A1"]["rows"][f"primary|{nm}"]["pred_min"] for m in brm})
# =================================================================== EXR2 (A2 route)
COMMITTED_X2 = {"canonical": "CUSP EXCLUDED", "alt": "CUSP EXCLUDED"}
X2C = jl(os.path.join(D12, "EXR2_wide_lens_xray_cusp_second", "exr2_a1_results.json"))
def x2(m): return jl(R("runs", f"exr2_{m}", "exr2_a1_results.json"))
X2L = x2("law"); kam, kap, kaw = 0.0, 0.0, True
for k in ["primary"] + list(X2C["partG"]["brackets"]):
    a = X2L["partG"]["primary"] if k == "primary" else X2L["partG"]["brackets"][k]; c = X2C["partG"]["primary"] if k == "primary" else X2C["partG"]["brackets"][k]
    kam = max(kam, abs(a["meas"] / c["meas"] - 1), abs(a["sigma"] / c["sigma"] - 1))
    for f in c["fam"]:
        kap = max(kap, abs(a["fam"][f]["pred"] / c["fam"][f]["pred"] - 1)); kaw &= a["fam"][f]["word"] == c["fam"][f]["word"]
    kaw &= a["word"] == c["word"]
KA["KA-G3 exr2 (A2)"] = dict(ok=bool(kam <= 1e-9 and kap <= 0.03 and kaw), meas_max_rel=kam, pred_max_rel=kap, words=kaw)
P(f"  {'PASS' if KA['KA-G3 exr2 (A2)']['ok'] else 'FAIL'} KA-G3 EXR2 (A2 route): measured stacks max rel {kam:.1e} (1e-9); least predictions max rel {kap:.4f} (0.03); words {kaw}")
for part, pm, brm in (("A", "adopted", ("Mm", "Mp")), ("C", "memb_P", ("memb_F", "memb_S"))):
    LAB[("exr2", part)] = {}; A = x2(pm)
    for nm in FOOTS:
        w = A["partG"]["primary"]["word"][nm]; bw = {k: b["word"][nm] for k, b in A["partG"]["brackets"].items()}; bw.update({m: x2(m)["partG"]["primary"]["word"][nm] for m in brm})
        lb, fl = lab(w, COMMITTED_X2[nm], bw)
        f0 = A["partG"]["primary"]["fam"][f"{nm}|Z0.0"]; f3 = A["partG"]["primary"]["fam"][f"{nm}|Z0.3"]
        rc = {z: X2C["partG"]["primary"]["fam"][f"{nm}|{z}"]["pred"] * A["partG"]["primary"]["fam"][f"{nm}|{z}"]["pred"] / X2L["partG"]["primary"]["fam"][f"{nm}|{z}"]["pred"] for z in ("Z0.0", "Z0.3")}
        LAB[("exr2", part)][nm] = dict(word=w, label=lb, flips=fl, pred_Z0=f0["pred"], pred_Z03=f3["pred"], law_Z0=X2L["partG"]["primary"]["fam"][f"{nm}|Z0.0"]["pred"],
                                       meas=A["partG"]["primary"]["meas"], sigma=A["partG"]["primary"]["sigma"], ratio_corrected=rc,
                                       body=jl(R("runs", f"exr2_{pm}", "driver.json"))["body"].get(f"{nm}|far|+0.10"),
                                       brackets={m: x2(m)["partG"]["primary"]["fam"][f"{nm}|Z0.0"]["pred"] for m in brm})
# in-mask X-ray, reported
REP = {}
if os.path.exists(R("runs", "gas_exr1_inmask.json")):
    Gi = jl(R("runs", "gas_exr1_inmask.json")); REP["exr1_inmask"] = {m: {nm: (Gi[m]["A1"]["rows"][f"primary|{nm}"]["pred_min"], Gi[m]["A1"]["rows"][f"primary|{nm}"]["word"]) for nm in FOOTS} for m in Gi if m != "_meta"}
for m in ("inmask_law", "inmask_adopted"):
    if os.path.exists(R("runs", f"exr2_{m}", "exr2_a1_results.json")):
        A = x2(m); REP[f"exr2_{m}"] = {nm: (A["partG"]["primary"]["fam"][f"{nm}|Z0.0"]["pred"], A["partG"]["primary"]["word"][nm]) for nm in FOOTS}
# =================================================================== KA-H, twins
H = jl(R("runs", "gas_kah.json")); KA["KA-H"] = dict(ok=bool(H["slow"]["ok"] and H["fast"]["ok"]), detail=H)
P(f"  {'PASS' if KA['KA-H']['ok'] else 'FAIL'} KA-H SI hand check: slow {H['slow'].get('id')} M2D rel {H['slow'].get('rel_M2D', float('nan')):+.1e}, P(R_E) rel {H['slow'].get('rel_P', float('nan')):+.1e}; "
  f"fast {H['fast'].get('id')} M2D rel {H['fast'].get('rel_M2D', float('nan')):+.1e}, P(R_E) rel {H['fast'].get('rel_P', float('nan')):+.1e} (1e-3)")
EU = jl(R("reb1_euclid.json")); KA["KA-E"] = EU["KA_E"]; KA["KA-M"] = EU["KA_M"]
P(f"  {'PASS' if EU['KA_E']['ok'] else 'FAIL'} KA-E (RGE1's adopted and law runs reproduced); {'PASS' if EU['KA_M']['ok'] else 'FAIL'} KA-M (max rel {EU['KA_M']['maxrel']:.1e})")
TW = {}
if os.path.exists(R("reb1_euclid_MUTATE.json")): TW["KA-E"] = jl(R("reb1_euclid_MUTATE.json"))["KA_E"]["ok"]
if os.path.exists(R("runs", "gas_kah_MUTATE.json")):
    h = jl(R("runs", "gas_kah_MUTATE.json")); TW["KA-H"] = bool(h["slow"].get("ok") and h["fast"].get("ok")); TW["KA-H detail"] = {b: (h[b].get("rel_M2D"), h[b].get("rel_P")) for b in ("slow", "fast")}
twin_ok = (TW.get("KA-E") is False) and (TW.get("KA-H") is False)
RES["twin"] = dict(TW, bites=twin_ok); P(f"  wrong twin (A1): KA-E {'passes' if TW.get('KA-E') else 'fails'}, KA-H {'passes' if TW.get('KA-H') else 'fails'} -> {'BITES' if twin_ok else 'DOES NOT BITE'}")
# =================================================================== Part B, Part C G3
def g3(m, d=HERE): return jl(os.path.join(d, "runs", f"euc13_{m}", "euc13_results.json"))
def same(a, b, tol=1e-9):
    if isinstance(a, dict): return isinstance(b, dict) and sorted(a) == sorted(b) and all(same(a[k], b[k], tol) for k in a)
    if isinstance(a, list): return isinstance(b, list) and len(a) == len(b) and all(same(x, y, tol) for x, y in zip(a, b))
    if isinstance(a, float) or isinstance(b, float): return abs(float(a) - float(b)) <= tol
    return a == b
F1L = g3("F1a_law"); E18F1a = jl(os.path.join(EUC18R, "F1a", "euc13_results.json"))
KA["KA-B"] = dict(ok=bool(same(F1L["gate"], E18F1a["gate"]) and same(F1L["members"], E18F1a["members"])))
P(f"  {'PASS' if KA['KA-B']['ok'] else 'FAIL'} KA-B F1a_law gate block and members equal EUC18's runs/F1a to 1e-9")
COM18 = jl(os.path.join(EUC18R, "primary", "euc13_results.json"))["gate"]
RG = {m: g3(m, RGE1) for m in ("adopted", "Mm", "Mp", "F1b_adopted")}; F1A = g3("F1a_adopted")
G3B, G3C = {}, {}
for q, key in (("Q1", "word"), ("Q2", "f25_word")):
    for nm in FOOTS:
        w = RG["adopted"]["gate"][nm][key]; bw = {m: RG[m]["gate"][nm][key] for m in ("Mm", "Mp", "F1b_adopted")}; bw["F1a_adopted"] = F1A["gate"][nm][key]
        lb, fl = lab(w, COM18[nm][key], bw)
        G3B[(q, nm)] = dict(word=w, label=lb, flips=fl, F1a_adopted=F1A["gate"][nm][key], F1a_law=F1L["gate"][nm][key],
                            F1a_adopted_f25_lo_min=min(x["lo"] for x in F1A["gate"][nm]["f25"]), F1a_adopted_bmed=[(x["lo"], x["hi"]) for x in F1A["gate"][nm]["b_med"]],
                            F1a_law_f25_lo_min=min(x["lo"] for x in F1L["gate"][nm]["f25"]))
        MJ = jl(R("reb1_membership.json")); FeqP = all(MJ["sets"]["F"][f] == MJ["sets"]["P"][f] for f in FOOTS)
        src = {"P": "memb_P", "F": "memb_P" if FeqP else "memb_F", "S": "memb_S"}
        if all(os.path.exists(R("runs", f"euc13_{src[v]}", "euc13_results.json")) for v in "PFS"):
            MP = {v: g3(src[v]) for v in "PFS"}; w = MP["P"]["gate"][nm][key]
            lb, fl = lab(w, COM18[nm][key], {v: MP[v]["gate"][nm][key] for v in "FS"})
            G3C[(q, nm)] = dict(word=w, label=lb, flips=fl, f25_lo_min={v: min(x["lo"] for x in MP[v]["gate"][nm]["f25"]) for v in "PFS"},
                                bmed={v: [(round(x["lo"], 4), round(x["hi"], 4)) for x in MP[v]["gate"][nm]["b_med"]] for v in "PFS"})
# =================================================================== G8 bound against the re-run
q = {"canonical": 0.183, "alt": 0.143}; G8 = {}
for nm in FOOTS:
    y = [LAB[("euc21", "A")][nm]["fam"][f][0] / LAB[("euc21", "A")][nm]["law"][f] for f in ("B30", "B100", "G2")]
    xr = [LAB[("exr1", "A")][nm]["pred"] / LAB[("exr1", "A")][nm]["law"], LAB[("exr2", "A")][nm]["pred_Z0"] / LAB[("exr2", "A")][nm]["law_Z0"]]
    ok = all(1 - 2 * q[nm] <= v <= 1 + 2 * q[nm] for v in y) and all((1 - 2 * q[nm]) ** 2 <= v <= (1 + 2 * q[nm]) ** 2 for v in xr)
    G8[nm] = dict(y_ratios=y, xray_ratios=xr, word="BOUND CONFIRMED" if ok else "BOUND EXCEEDED")
# =================================================================== rows
def row(labels):
    ls = [l for l in labels]
    w = "ROW 41 READING CHANGED UNDER THE ADOPTED RULE" if any("CHANGED" in l and "UNCHANGED" not in l for l in ls) else "ROW 41 READING UNCHANGED UNDER THE ADOPTED RULE"
    return w + (", FRAGILE" if any("FRAGILE" in l for l in ls) else "")
kaA = all(KA[k]["ok"] for k in ("KA-G1 esz1", "KA-G1 euc21", "KA-G2 exr1", "KA-G3 exr2 (A2)", "KA-H")) and twin_ok
ROW = {part: (row([LAB[(ln, part)][nm]["label"] for ln in ("esz1", "euc21", "exr1", "exr2") for nm in FOOTS]) if kaA else "NOT EVALUABLE") for part in ("A", "C")}
# =================================================================== print
P("\n## Part A / C, row 41: words and labels (least setting; y in 1e-6 arcmin^2, X-ray in 1e-15 erg/s/cm^2)")
for part in ("A", "C"):
    P(f"\n[Part {part}{' (membership P re-solved with the boost; brackets F, S)' if part == 'C' else ' (membership EUC20; brackets lane + Mm / Mp)'}]")
    for ln in ("esz1", "euc21", "exr1", "exr2"):
        for nm in FOOTS:
            x = LAB[(ln, part)][nm]
            if ln in ("esz1", "euc21"):
                det = "; ".join(f"{f} {1e6 * x['law'][f]:.2f} -> {1e6 * x['fam'][f][0]:.2f} {x['fam'][f][1]} (fast {x['body'][f]['n_fast']}, Mg med {x['body'][f]['Mg_med']:.2e}, no gas {x['body'][f]['frac_zero']:.2f})" for f in FAMS)
            elif ln == "exr1":
                det = f"pred {1e15 * x['law']:.1f} -> {1e15 * x['pred']:.1f} against {1e15 * x['meas']:+.2f} +- {1e15 * x['sigma']:.2f} (fast {x['info']['n_fast']}, Mg med {x['info']['Mg_med']:.2e}, no gas {x['info']['frac_zero']:.2f})"
            else:
                det = f"Z0 {1e15 * x['law_Z0']:.2f} -> {1e15 * x['pred_Z0']:.2f} (ratio-corrected {1e15 * x['ratio_corrected']['Z0.0']:.2f}), Z0.3 {1e15 * x['pred_Z03']:.1f}, against {1e15 * x['meas']:+.2f} +- {1e15 * x['sigma']:.2f}; body {x['body']}"
            P(f"  {ln:6s} {nm:9s} {x['word']:28s} {x['label']:30s} flips {x['flips'] or '-'} | {det}")
    P(f"  -> {ROW[part]}")
P(f"\nG8 bound (RGE1) against the re-run: " + "; ".join(f"{nm}: y ratios {', '.join(f'{v:.3f}' for v in G8[nm]['y_ratios'])}, X-ray {', '.join(f'{v:.3f}' for v in G8[nm]['xray_ratios'])} -> {G8[nm]['word']}" for nm in FOOTS))
P("\n## Part B: G3 with EUC18's F1a bracket added")
for k, v in G3B.items(): P(f"  {k[0]} {k[1]}: adopted {v['word']}; F1a_adopted {v['F1a_adopted']} (lowest f25 lo {v['F1a_adopted_f25_lo_min']:.4f}; law F1a {v['F1a_law_f25_lo_min']:.4f}); {v['label']} flips {v['flips'] or '-'}")
if G3C:
    P("\n## Part C: G3 with membership P (F, S)")
    for k, v in G3C.items(): P(f"  {k[0]} {k[1]}: P {v['word']}; {v['label']} flips {v['flips'] or '-'}; f25 lo min {v['f25_lo_min']}; b_med {v['bmed']['P']}")
P("\n## Part C, Euclid gates (from reb1_euclid.json)")
for gid, g in EU["gates"].items():
    for nm in FOOTS:
        f = g["ft"][nm]; P(f"  {gid} row {g['row']} {nm}: committed {f['committed']}; P {f['P']} (F {f['F']}, S {f['S']}); {f['label']}; P value {f['val']['P']}")
P("  membership: " + json.dumps(EU["membership"]))
P("\nReported (no word), in-mask X-ray: " + json.dumps(REP))
RES.update(KA=KA, labels={f"{k[0]}|{k[1]}": v for k, v in LAB.items()}, row41=ROW, G8=G8, G3_partB={f"{a}|{b}": v for (a, b), v in G3B.items()},
           G3_partC={f"{a}|{b}": v for (a, b), v in G3C.items()}, euclid=EU["gates"], membership=EU["membership"], reported=REP)
P("\nkappa = 1/2 and 5.41 FITTED. Rule 6 stays ADOPTED. Adopts nothing.")
json.dump(RES, open(R("reb1_result.json"), "w"), indent=1, default=float); open(R("reb1_result.out"), "w").write("\n".join(OUT) + "\n")

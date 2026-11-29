#!/usr/bin/env python3
"""PMX1 grader (FROZEN_CRITERIA.md sections 3-5): reads runs/*.json, shk1_runs/*_pmx1.json and pmx1_tolerance.json;
applies the frozen word rule per footing and arm, the dwarf end, Q3, MUTATE, the SHK1 comparison and the Jeans check.
    nice -n 19 python3 -I -B pmx1_grade.py   -> pmx1_grade.out / .json
Footings never pooled. Cold dark energy is a gravitating field component, never a particle. Adopts nothing.
kappa = 1/2 FITTED; not theory closed. The CA / CP switch is an explicit gate whose energy is unpaid."""
import os, json, glob, math, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
B = 0.3
def gb(r): return r / (r * r + B * B) ** 1.5
def slaw(y): return (-y + np.sqrt(y * y + 4 * y)) / 2
def sroot(c):
    c = np.asarray(c, float); out = np.full(c.shape, np.nan); ok = c >= 0
    out[ok] = (-c[ok] + np.sqrt(c[ok] ** 2 + 4 * c[ok])) / 2; return out
RGRID = np.geomspace(0.05, 100.0, 400)
T0 = time.time(); OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
tol = json.load(open(os.path.join(HERE, "pmx1_tolerance.json")))
FMAX = {(c["footing"], c["logMb"], c["k"]): c for c in tol["cells"]}
runs = {}
for f in sorted(glob.glob(os.path.join(HERE, "runs", "*.json"))):
    d = json.load(open(f)); runs[os.path.basename(f)[:-5]] = d
def rid(arm, fo, lM, k=None, A=None):
    t = f"{arm}_{fo}_{lM:g}" + (f"_k{k}" if arm in ("CA", "CP") else "") + (f"_A{A:g}" if A is not None else "")
    return runs.get(t)
FOOT = ("canonical", "alt"); MASS = (9.4, 10.45); KS = (2, 3)
RES = dict(criteria_sha256=open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0], arms={}, words={}, mutate={}, q3=[], jeans=[], ka={})
P(f"PMX1 grade. criteria sha256 {RES['criteria_sha256']}. kappa = 1/2 FITTED; not theory closed. Footings never pooled.")

# ---------------------------------------------------------------- known answers
ka = {}
for fo in FOOT:
    kas = [rid("KAS", fo, m, A=None) for m in MASS]
    ka[(fo, "KAS")] = all(r is not None and r["status"] == "done" and r["KAS_maxdev"] is not None and r["KAS_maxdev"] <= 1e-3 for r in kas)
    dus = [rid("dust", fo, m) for m in MASS]
    kad = []
    for m, r in zip(MASS, dus):
        ok = r is not None and r["status"] == "done" and r["E_drift"] <= 1e-2 and r["R1_over_xta"] == r["R1_over_xta"] and r["R1_over_xta"] <= 0.5
        kad.append(ok)
        if r is not None:
            P(f"KA-D [{fo}] log M_b {m}: drift {r['E_drift']:.1e}, R1/x_ta {r['R1_over_xta']:.3f} (line <= 0.5), R2/R1 {r['R2_over_R1']:.3f} (0.682), "
              f"R3/R1 {r['R3_over_R1']:.3f} (0.535), shells with 0/1/2/3 passages {r['ncent_hist'][:4]} -> {'PASS' if ok else 'FAIL'}")
        else:
            P(f"KA-D [{fo}] log M_b {m}: run missing -> FAIL")
    ka[(fo, "KAD")] = all(kad)
    for m, r in zip(MASS, kas):
        if r is not None:
            P(f"KA-S [{fo}] log M_b {m}: held law at rest to t0 ({r['steps']} steps): max |r/r0 - 1| = {r['KAS_maxdev']:.2e} -> {'PASS' if r['KAS_maxdev'] <= 1e-3 else 'FAIL'}")
    P(f"[{fo}] KA-S {'PASS' if ka[(fo, 'KAS')] else 'FAIL'}; KA-D {'PASS' if ka[(fo, 'KAD')] else 'FAIL'}")
RES["ka"] = {f"{a}|{b}": v for (a, b), v in ka.items()}

# ---------------------------------------------------------------- per-arm cells and words
def cells_of(arm, fo, A=None):
    out = []
    for m in MASS:
        for k in KS:
            r = rid(arm, fo, m, k=k, A=A) if arm in ("CA", "CP") else rid(arm, fo, m, A=A)
            if r is None:
                out.append(dict(logMb=m, k=k, missing=True)); continue
            ro = (r.get("readouts") or {}).get(str(k))
            ne = r["not_evaluable"] or ro is None
            c = dict(logMb=m, k=k, missing=False, NE=bool(ne), drift=r["E_drift"], clip=r["clip_frac"], status=r["status"])
            if ro is not None:
                c.update({q: ro[q] for q in ("L", "L_tr", "L_deep", "S1", "D_shot", "S1_pass", "S2_C", "S2_pass", "fluct_W2", "fluct_W0", "fluct_ratio",
                                             "D_k", "D_k_sd", "D_k_in_band", "f_osc", "layout_pass", "stationary", "Delta_med_signed")})
            c["fmax"] = FMAX[(fo, m, k)]["fmax"]; c["fmax_F1"] = FMAX[(fo, m, k)]["fmax_F1_all"]
            out.append(c)
    return out
def word(cells, ka_ok, frac_ne=0.25, dwarf=False):
    if not ka_ok:
        return "NOT EVALUABLE (KA)"
    nne = sum(c["missing"] or c["NE"] for c in cells)
    if (dwarf and nne > 0) or (not dwarf and nne > frac_ne * len(cells)):
        return "NOT EVALUABLE (clip / step cap / missing)"
    ev = [c for c in cells if not (c["missing"] or c["NE"])]
    nst = sum(not c["stationary"] for c in ev)
    if nst >= 0.5 * len(ev):
        return "DOES NOT PHASE-MIX"
    if all(c["stationary"] and c["layout_pass"] and c["D_k_in_band"] for c in ev):
        return "PHASE MIXING SUFFICES"
    off = [c for c in ev if not c["layout_pass"]]
    if len(off) >= 0.5 * len(ev) and all(c["f_osc"] == c["f_osc"] and c["f_osc"] > c["fmax"] for c in off):
        return "TOLERANCE TOO TIGHT"
    return "STATIONARY OFF THE LAYOUT"
ARMS = [("CA", None), ("CP", None), ("Hcoh", 0.03), ("Hcoh", 0.1), ("Hcoh", 0.3), ("Hinc", 0.3), ("Hinc", 1.0), ("MT1", 0.1), ("MT2", 0.1), ("MT3", 0.1)]
for arm, A in ARMS:
    lab = arm + (f"({A:g})" if A is not None else "")
    for fo in FOOT:
        cs = cells_of(arm, fo, A)
        kaok = ka[(fo, "KAD")] if arm in ("CA", "CP") else ka[(fo, "KAS")]
        # KA-E per run
        kae = all(c["missing"] or c["drift"] <= 1e-2 for c in cs)
        wd = word(cs, kaok and kae); wdw = word([c for c in cs if c["logMb"] == 9.4], kaok and kae, dwarf=True)
        RES["arms"][f"{lab}|{fo}"] = dict(cells=cs, word=wd, dwarf_word=wdw, KA_E=kae)
        P(f"\n{lab} [{fo}]: word {wd}; dwarf end (9.4) {wdw}; KA-E {'PASS' if kae else 'FAIL'}")
        for c in cs:
            if c["missing"]:
                P(f"   log M_b {c['logMb']} k {c['k']}: MISSING"); continue
            if "L" not in c:
                P(f"   log M_b {c['logMb']} k {c['k']}: NE (status {c['status']}, clip {c['clip']:.2e})"); continue
            P(f"   log M_b {c['logMb']:5.2f} k {c['k']}: L {c['L']:.3f} (tr {c['L_tr']:.3f}, deep {c['L_deep']:.3f}, signed med {c['Delta_med_signed']:+.3f}) | "
              f"S1 {c['S1']:.4f} (2 D_shot {2 * c['D_shot']:.4f}) {'ok' if c['S1_pass'] else 'FAIL'} | C {c['S2_C']:.2f} {'ok' if c['S2_pass'] else 'FAIL'} "
              f"(fluct W2 {c['fluct_W2']:.4f}, W0 {c['fluct_W0']:.4f}) | D_k {c['D_k']:.3f} +- {c['D_k_sd']:.3f} | f_osc {c['f_osc']:.4f} vs f_max {c['fmax']:.3f} (F1 {c['fmax_F1']:.3f}) | "
              f"drift {c['drift']:.1e} clip {c['clip']:.1e}{' NE' if c['NE'] else ''}")
# ---------------------------------------------------------------- lane words
P("")
for fo in FOOT:
    ca = RES["arms"][f"CA|{fo}"]
    mt1 = RES["arms"][f"MT1(0.1)|{fo}"]; mt3 = RES["arms"][f"MT3(0.1)|{fo}"]; mt2 = RES["arms"][f"MT2(0.1)|{fo}"]; h01 = RES["arms"][f"Hcoh(0.1)|{fo}"]
    def okc(c): return not c["missing"] and "L" in c
    b1 = all(okc(c) and (not c["S2_pass"]) and c["fluct_W0"] == c["fluct_W0"] and c["fluct_W2"] >= 0.7 * c["fluct_W0"] for c in mt1["cells"])
    pairs = [(a, b) for a, b in zip(mt2["cells"], h01["cells"]) if okc(a) and okc(b)]
    b2 = sum(a["L"] >= 1.5 * b["L"] for a, b in pairs) >= 3
    b3 = all(okc(c) and ((not c["layout_pass"]) or (not c["D_k_in_band"])) for c in mt3["cells"]) and mt3["word"] != "PHASE MIXING SUFFICES"
    RES["mutate"][fo] = dict(MT1=b1, MT2=b2, MT3=b3, MT2_ratios=[a["L"] / b["L"] if b["L"] > 0 else float("nan") for a, b in pairs])
    lane = ca["word"]
    if not (b1 and b3):
        lane = "NOT EVALUABLE (MUTATE blind)"
    RES["words"][fo] = dict(lane=lane, dwarf=ca["dwarf_word"] if (b1 and b3) else "NOT EVALUABLE (MUTATE blind)",
                            held_only={k.split("|")[0]: v["word"] for k, v in RES["arms"].items() if k.endswith("|" + fo) and k.startswith("H")},
                            held_only_dwarf={k.split("|")[0]: v["dwarf_word"] for k, v in RES["arms"].items() if k.endswith("|" + fo) and k.startswith("H")})
    P(f"[{fo}] MUTATE: MT1 same period {'BITES' if b1 else 'DOES NOT BITE'}; MT2 f x 3 {'BITES' if b2 else 'DOES NOT BITE'} "
      f"(L ratios {['%.2f' % x for x in RES['mutate'][fo]['MT2_ratios']]}); MT3 push off {'BITES' if b3 else 'DOES NOT BITE'}")
    P(f"[{fo}] LANE WORD (CA): {lane}; dwarf end: {RES['words'][fo]['dwarf']}")
    P(f"[{fo}] held-only words: {RES['words'][fo]['held_only']}; dwarf end: {RES['words'][fo]['held_only_dwarf']}")
# ---------------------------------------------------------------- Q3
P("\nQ3: f_osc left by the switch (W2 mean) vs f_osc,max (graded = max(F1, F2); F1 shown)")
for fo in FOOT:
    for arm in ("CA", "CP"):
        for c in RES["arms"][f"{arm}|{fo}"]["cells"]:
            if c["missing"] or "f_osc" not in c:
                P(f"   [{fo}] {arm} log M_b {c['logMb']} k {c['k']}: no readout"); continue
            fb = "BELOW" if c["f_osc"] <= c["fmax"] else "ABOVE"; f1 = "BELOW" if c["f_osc"] <= c["fmax_F1"] else "ABOVE"
            RES["q3"].append(dict(footing=fo, arm=arm, logMb=c["logMb"], k=c["k"], f_osc=c["f_osc"], fmax=c["fmax"], fmax_F1=c["fmax_F1"], word=fb, word_F1=f1, NE=c["NE"]))
            P(f"   [{fo}] {arm} log M_b {c['logMb']:5.2f} k {c['k']}: f_osc {c['f_osc']:.4f} -> {fb} f_max {c['fmax']:.3f}; {f1} F1 {c['fmax_F1']:.3f}{' (cell NE)' if c['NE'] else ''}")
# ---------------------------------------------------------------- SHK1 comparison
P("\nSHK1 MAIN S1 (C1) comparison, modified copy")
RES["shk1"] = {}
for fo in FOOT:
    cs = []
    for m in MASS:
        f = os.path.join(HERE, "shk1_runs", f"main_{fo}_{m:g}_N400_pmx1.json")
        d = json.load(open(f)) if os.path.exists(f) else None
        import numpy as _np
        ref = _np.load(os.path.join(HERE, "..", "SHK1_shock_heat_pays_switch", "fluid_runs_S1", f"main_{fo}_{m:g}_N400.npz"))["D2s"][-1]
        kaok = d is not None and abs(d["D2_end"] / float(ref) - 1) <= 1e-9
        for k in KS:
            ro = d["readouts"][str(k)]
            c = dict(logMb=m, k=k, missing=False, NE=bool(d["clip_frac"] > 0.01), **{q: ro[q] for q in ("L", "L_tr", "L_deep", "S1", "D_shot", "S1_pass", "S2_C", "S2_pass", "D_k",
                     "D_k_in_band", "f_osc", "f_th", "layout_pass", "stationary", "Delta_med_signed")})
            c["f_osc"] = ro["f_osc"] + ro["f_th"]; c["fmax"] = FMAX[(fo, m, k)]["fmax"]; c["KA_SHK"] = kaok; cs.append(c)
            P(f"   [{fo}] log M_b {m:5.2f} k {k}: KA-SHK {'PASS' if kaok else 'FAIL'} | L {c['L']:.3f} (signed {c['Delta_med_signed']:+.3f}) | S1 {c['S1']:.4f} C {c['S2_C']:.2f} | "
              f"D_k {c['D_k']:.3f} | f_osc kin {ro['f_osc']:.4f} + th {ro['f_th']:.4f} vs f_max {c['fmax']:.3f} (F1 {FMAX[(fo, m, k)]['fmax_F1_all']:.3f})")
    wd = word(cs, all(c["KA_SHK"] for c in cs)); wdw = word([c for c in cs if c["logMb"] == 9.4], all(c["KA_SHK"] for c in cs), dwarf=True)
    RES["shk1"][fo] = dict(cells=cs, word=wd, dwarf_word=wdw)
    P(f"   [{fo}] SHK1 C1 word: {wd}; dwarf end {wdw}")
# ---------------------------------------------------------------- Jeans closure check (reported)
P("\nJeans closure check (reported): A3 with the measured W2 Pi and lambda against the measured held s, median |log10(s_pred/s_meas)| on G60")
for fo in FOOT:
    for arm, A in (("Hcoh", 0.1), ("Hcoh", 0.3), ("Hinc", 0.3), ("Hinc", 1.0)):
        for m in MASS:
            r = rid(arm, fo, m, A=A)
            if r is None or not r.get("readouts"):
                continue
            ro = r["readouts"]["2"]; Qb = np.array(ro["_QbR2"]); Pi = np.array(ro["_Pi2"])
            rc = np.sqrt(RGRID[1:] * RGRID[:-1]); QbC = np.interp(np.log(rc), np.log(RGRID), Qb)
            lam = np.gradient(QbC, rc); lam = np.maximum(lam, 1e-9)
            dPi = np.gradient(Pi, rc); delta = -dPi / lam; y = gb(rc)
            sp_ = sroot(y - delta); sm = QbC / rc**2
            G = np.array(ro["_G"]); spG = np.interp(np.log(G), np.log(rc), sp_); smG = np.interp(np.log(G), np.log(rc), sm)
            ok = np.isfinite(spG) & (spG > 0) & (smG > 0)
            med = float(np.median(np.abs(np.log10(spG[ok] / smG[ok])))) if ok.any() else float("nan")
            unh = int((~np.isfinite(spG)).sum())
            RES["jeans"].append(dict(footing=fo, arm=arm, A=A, logMb=m, median_abs_dex=med, unheld_points=unh))
            P(f"   [{fo}] {arm}({A:g}) log M_b {m:5.2f}: median |log10(s_pred/s_meas)| {med:.3f} dex; G60 points with delta > y: {unh}")
# ---------------------------------------------------------------- f_osc vs layout across the held arms (reported)
P("\nHeld arms, W2 f_osc against the layout L (reported): per footing, arm(A): f_osc range | L range | D_k range | C range | W2/W0 fluctuation")
RES["fosc_L"] = []
for fo in FOOT:
    for arm, A in (("Hcoh", 0.03), ("Hcoh", 0.1), ("MT2", 0.1), ("Hcoh", 0.3), ("Hinc", 0.3), ("Hinc", 1.0), ("MT3", 0.1)):
        cs = [c for c in RES["arms"].get(f"{arm}({A:g})|{fo}", {}).get("cells", []) if not c["missing"] and "L" in c]
        if not cs:
            continue
        rng = lambda q: (min(c[q] for c in cs), max(c[q] for c in cs))
        fr = [c["fluct_W2"] / c["fluct_W0"] for c in cs if c["fluct_W0"] == c["fluct_W0"] and c["fluct_W0"] > 0]
        RES["fosc_L"].append(dict(footing=fo, arm=arm, A=A, f_osc=rng("f_osc"), L=rng("L"), D_k=rng("D_k"), C=rng("S2_C")))
        P(f"   [{fo}] {arm}({A:g}): f_osc {rng('f_osc')[0]:.4f}-{rng('f_osc')[1]:.4f} | L {rng('L')[0]:.4f}-{rng('L')[1]:.4f} | D_k {rng('D_k')[0]:.3f}-{rng('D_k')[1]:.3f} | "
          f"C {rng('S2_C')[0]:.2f}-{rng('S2_C')[1]:.2f} | W2/W0 {min(fr) if fr else float('nan'):.2f}-{max(fr) if fr else float('nan'):.2f}")
P(f"\nruntime {time.time() - T0:.1f} s. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
json.dump(RES, open(os.path.join(HERE, "pmx1_grade.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "pmx1_grade.out"), "w").write("\n".join(OUT) + "\n")

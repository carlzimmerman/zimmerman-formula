#!/usr/bin/env python3
"""REB1 Part C for the Euclid rows (CRITERIA.md section 4): membership above v* re-solved with the boost, and RGE1's
light gates G1, G2, G4, G5, G6 re-run with it, through each lane's own code with RGE1's wrapper (rge1_run.py:145-205
re-stated here: run_source, gate_R3, gate_G6). Known answers KA-E (RGE1's adopted runs with EUC20's membership; law
mode = RGE1's KA6) and KA-M. Writes reb1_membership.json, runs/euclid_<mode>/, reb1_euclid.json.
  nice -n 19 python3 -I -B reb1_euclid.py [--mutate]
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import os, sys, io, csv, json, math, time, builtins, runpy, contextlib, importlib.util
import numpy as np
T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import reb1_common as C                                               # noqa: E402
RL, REPO, FOOTS = C.RL, C.REPO, C.FOOTS; TAG = "_MUTATE" if C.MUT else ""
D13, D14 = os.path.join(REPO, "closure_2026_11_13"), os.path.join(REPO, "closure_2026_11_14")
EUC17D = os.path.join(D13, "EUC17_mask_aperture_mass_reread"); EUC20D = os.path.join(D14, "EUC20_mask_mass_grade_b_reread")
EUC16D = os.path.join(D13, "EUC16_better_arc_finder_source_redshifts")
MASKS = [os.path.join(EUC17D, "euc17_masks.csv"), os.path.join(D14, "EUC19_grade_b_mask_table", "euc19_masks.csv")]
OUT = []; RES = dict(lane="REB1", part="C (Euclid rows)", criteria="de2b605e3e", amendments=["A1", "A2"], twin=C.MUT)
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
def finish(code):
    RES["wall_s"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, f"reb1_euclid{TAG}.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
    open(os.path.join(HERE, f"reb1_euclid{TAG}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)

E = RL.import_euc1(); RL.install(E); RL.CFG["tables"] = C.tables()
rows_all, _ = E.load(C.DATA); E.OUT.clear(); BYID = {r["id"]: r for r in rows_all}
Sm, _ = E.select(rows_all, ("A", "B"))
LNJ = {r["unique_identifier"]: r for r in csv.DictReader(open(RL.MEMB_CSV, newline=""))}
SM = {"canonical": "s_model_can", "alt": "s_model_alt"}

# ================================================================== membership re-solved with the boost
MR = {}
for t in MASKS:
    for r in csv.DictReader(open(t, newline="")):
        if r["has_mask"] == "1": MR[r["unique_identifier"]] = float(r["mask_radius_arcsec"])
SL = [r for r in Sm if r["id"] in LNJ and r["id"] in MR]
lf = np.array([math.log10(float(E.M2D_frac(MR[r["id"]], r["te"], r["n"]))) for r in SL]); lmin = E.arr(SL, "lm") - lf
ids = [r["id"] for r in SL]; lcom = np.array([float(LNJ[i]["log_Mstar_common"]) for i in ids])
P(f"REB1 Part C (Euclid){' WRONG TWIN' if C.MUT else ''}: {len(SL)} of {len(Sm)} lenses of S in EUC20's LNJ1 file with a mask")
# KA-M: the arithmetic of s at the stars' own mass
smod = {ft: np.array([float(LNJ[i][SM[ft]]) for i in ids]) for ft in FOOTS}
def s_of(ft, b): return smod[ft] * (10.0 ** (b + lmin - lcom)) ** (1.0 / 3.0)
kam = max(float(np.max(np.abs(s_of(ft, lcom - lmin) / smod[ft] - 1.0))) for ft in FOOTS)
RES["KA_M"] = dict(maxrel=kam, ok=bool(kam <= 1e-9)); P(f"  {'PASS' if kam <= 1e-9 else 'FAIL'} KA-M s_boost at the common-scale stars equals s_model: max rel {kam:.1e}")
RL.CFG.update(mode="adopted", shift=0.0, fast=True)
eng, z, RE, Re, n, _ = E.build(SL, lm=lmin); Mt = math.pi * RE ** 2 * E.EUCLID.sigcr(z, E.ZS_INF)
B = {}
for br, fi in (("slow", {ft: set() for ft in FOOTS}), ("fast", {ft: set(ids) for ft in FOOTS})):
    RL.CFG["fast_ids"] = fi
    eng, *_ = E.build(SL, lm=lmin)
    for ft in FOOTS: B[(br, ft)] = eng.solve_b(Mt, E.FOOT[ft], "S")
MEMB = dict(sets={}, classes={}, n_lenses=len(ids))
for ft in FOOTS:
    ss, sf = s_of(ft, B[("slow", ft)]), s_of(ft, B[("fast", ft)])
    sets = {"P": ss >= 1.0, "F": (ss >= 1.0) | (sf >= 1.0), "S": (ss >= 1.0) & (sf >= 1.0)}
    for k, m in sets.items(): MEMB["sets"].setdefault(k, {})[ft] = sorted(i for i, x in zip(ids, m) if x)
    e20 = np.array([float(LNJ[i][SM[ft]]) >= 1.0 for i in ids])
    MEMB["classes"][ft] = dict(EUC20_fast=int(e20.sum()), consistent_slow=int(np.sum((ss < 1) & (sf < 1))), consistent_fast=int(np.sum((ss >= 1) & (sf >= 1))),
                               two_way=int(np.sum((ss < 1) & (sf >= 1))), none=int(np.sum((sf < 1) & (ss >= 1))), P=int(sets["P"].sum()), F=int(sets["F"].sum()), S=int(sets["S"].sum()),
                               b_slow_med=float(np.median(B[("slow", ft)])), b_fast_med=float(np.median(B[("fast", ft)])),
                               s_slow_med=float(np.median(ss)), s_model_med=float(np.median(smod[ft])),
                               EUC20_fast_still_fast_P=int(np.sum(e20 & sets["P"])))
    # LNJ1's band, reported (no word): fraction above the band among P-slow and P-fast
    ab = np.array([LNJ[i]["above_band_" + ("can" if ft == "canonical" else "alt")] == "1" for i in ids])
    MEMB["classes"][ft]["frac_above_band_P_slow"] = float(ab[~sets["P"]].mean()) if (~sets["P"]).any() else float("nan")
    MEMB["classes"][ft]["frac_above_band_P_fast"] = float(ab[sets["P"]].mean()) if sets["P"].any() else float("nan")
    P(f"  [{ft}] " + json.dumps(MEMB["classes"][ft]))
json.dump(MEMB, open(C.MEMB_JSON.replace(".json", TAG + ".json"), "w"), indent=1)
RES["membership"] = MEMB["classes"]

# ================================================================== the light gates (rge1_run.py:145-205, re-stated)
def run_source(src, argv, out_dir):
    os.makedirs(out_dir, exist_ok=True); real_open = builtins.open; sreal = os.path.realpath(os.path.dirname(src)); red = []
    def open_(file, mode="r", *a, **k):
        if isinstance(file, (str, os.PathLike)) and any(c in mode for c in "wax+"):
            p = os.path.realpath(os.fspath(file))
            if os.path.dirname(p) == sreal: red.append(os.path.basename(p)); file = os.path.join(out_dir, os.path.basename(p))
        return real_open(file, mode, *a, **k)
    argv0 = sys.argv; sys.argv = [src] + argv; builtins.open = open_; buf = io.StringIO(); code = 0
    try:
        with contextlib.redirect_stdout(buf): runpy.run_path(src, run_name="__main__")
    except SystemExit as ex: code = ex.code if isinstance(ex.code, int) else (0 if ex.code is None else 9)
    finally: builtins.open = real_open; sys.argv = argv0
    return code, sorted(set(red))
for k in ("EUC17_MUTATE", "EUC20_MUTATE", "EUC1_MUTATE", "EUC4_MUTATE"): os.environ.pop(k, None)
def load_mod(name, path):
    sp = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
X17 = load_mod("euc17_ro", os.path.join(EUC17D, "euc17.py")); M17 = X17.load_masks()
SRC16 = [r for r in csv.DictReader(open(os.path.join(EUC16D, "euc16_sources.csv"), newline="")) if r["in_P"] == "True" and r["class_TB"] == "SECURE" and r["b_S_canonical"].strip()]
MASK17 = {r["unique_identifier"]: float(r["mask_radius_arcsec"]) for r in csv.DictReader(open(os.path.join(EUC17D, "euc17_masks.csv"))) if r["has_mask"] == "1"}
Wm = [r for r in Sm if r["tE"] >= 1.7]
def gate_R3():
    sel = [BYID[r["unique_identifier"]] for r in SRC16]; zs = np.array([float(r["z_s"]) for r in SRC16])
    eng, z, RE, _, _, _ = E.build(sel); out = {}; bt = {}
    for nm in FOOTS: bt[nm] = eng.solve_b(math.pi * RE ** 2 * E.EUCLID.sigcr(z, zs), E.FOOT[nm], "S")
    ids_ = [r["id"] for r in sel]; te = E.arr(sel, "te"); n = E.arr(sel, "n")
    for v in ("primary", "F1a", "F1b", "F2", "F3a", "F3b"):
        lf = X17.logf(ids_, te, n, v, M17); out[v] = {}
        for nm in FOOTS:
            st = E.stats(bt[nm] + lf); st["word"] = X17.word_gate(st); out[v][nm] = st
    return out
def gate_G6():
    out = {}
    for v, sc in (("primary", 1.0), ("F1a", 0.80), ("F1b", 1.25)):
        lf = np.array([math.log10(float(E.M2D_frac(MASK17[r["id"]], r["te"] * sc, r["n"]))) for r in Wm])
        eng, z, RE, Re, n, _ = E.build(Wm, lm=E.arr(Wm, "lm") - lf); Mt = math.pi * RE ** 2 * E.EUCLID.sigcr(z, E.ZS_INF); out[v] = {}
        for nm in FOOTS:
            base = eng.M2D(1.0, E.FOOT[nm], "S"); need = Mt > base; dM = np.where(need, Mt - base, 0.0)
            q3 = lambda x: [float(t) for t in np.percentile(x, [50, 16, 84])]
            out[v][nm] = dict(N=len(Wm), frac_need=float(np.mean(need)), dM_Msun=q3(dM / E.MSUN), share=q3(dM / Mt))
    return out
MODES = [("law", "law", "EUC20"), ("adoptedE20", "adopted", "EUC20")] + ([] if C.MUT else [("memb_P", "adopted", "P"), ("memb_F", "adopted", "F"), ("memb_S", "adopted", "S")])
RUN = {}
for md, lay, mb in MODES:
    fi = C.membership(mb) if mb == "EUC20" else {ft: set(MEMB["sets"][mb][ft]) for ft in FOOTS}
    if md in ("memb_F", "memb_S") and all(fi[ft] == set(MEMB["sets"]["P"][ft]) for ft in FOOTS):
        RUN[md] = "same as memb_P"; P(f"[{md}] same sets as P: not re-run"); continue
    RL.CFG.update(mode=lay, shift=0.0, fast=True, fast_ids=fi); t1 = time.time(); od = os.path.join(HERE, "runs", "euclid_" + md + TAG); RUN[md] = {}
    c17, _ = run_source(os.path.join(EUC17D, "euc17.py"), ["--data-dir", C.DATA, "--A2"], os.path.join(od, "euc17"))
    RUN[md]["euc17"] = json.load(open(os.path.join(od, "euc17", "euc17_A2_results.json")))
    c20, _ = run_source(os.path.join(EUC20D, "euc20_bins.py"), ["--data-dir", C.DATA], os.path.join(od, "euc20"))
    RUN[md]["euc20"] = json.load(open(os.path.join(od, "euc20", "euc20_bins_results.json")))
    RUN[md]["R3"] = gate_R3(); RUN[md]["G6"] = gate_G6()
    P(f"[{md}] EUC17 exit {c17}; EUC20 exit {c20}; {time.time() - t1:.0f} s")
for md in ("memb_F", "memb_S"):
    if RUN.get(md) == "same as memb_P": RUN[md] = RUN["memb_P"]

# ================================================================== KA-E
RG = os.path.join(C.RGE1, "runs")
def same_st(a, b, tp=1e-9, tb=0.01):
    if a.get("word") != b.get("word") or a.get("N") != b.get("N"): return False
    return all(abs(a[k] - b[k]) <= tp for k in ("f25", "f0", "b_med")) and all(abs(a[k] - b[k]) <= tb for k in ("f25_lo", "f25_hi", "b_med_lo", "b_med_hi"))
ka = {}
for md, rg in (("law", "law"), ("adoptedE20", "adopted")):
    C17 = json.load(open(os.path.join(RG, rg, "euc17", "euc17_A2_results.json"))); C20 = json.load(open(os.path.join(RG, rg, "euc20", "euc20_bins_results.json")))
    ka[md + " EUC17 A2"] = all(same_st(RUN[md]["euc17"]["reread"][v][g]["stats"]["S_" + nm], C17["reread"][v][g]["stats"]["S_" + nm]) for v in C17["reread"] for g in ("R1", "R2 W_B") for nm in FOOTS)
    ka[md + " EUC20 bins"] = all(same_st(RUN[md]["euc20"]["reread"][v][g]["S_" + nm], C20["reread"][v][g]["S_" + nm]) for v in C20["reread"] for g in ("secondary", "complement", "W_B") for nm in FOOTS)
pr = {"law": ((0.1920, 0.1735), None), "adoptedE20": ((0.1847, 0.1670), (0.2718, 0.2472))}
for md, (bm, sh) in pr.items():
    ka[md + " R3 b_med"] = all(abs(RUN[md]["R3"]["primary"][nm]["b_med"] - x) <= 5e-5 for nm, x in zip(FOOTS, bm))
    if sh: ka[md + " G6 share"] = all(abs(RUN[md]["G6"]["primary"][nm]["share"][0] - x) <= 5e-5 for nm, x in zip(FOOTS, sh))
for k, v in ka.items(): P(f"  {'PASS' if v else 'FAIL'} KA-E {k}")
RES["KA_E"] = dict(detail=ka, ok=bool(all(ka.values())))
if C.MUT or not RES["KA_E"]["ok"] or not RES["KA_M"]["ok"]:
    P("A known answer fails" + (" (wrong twin)" if C.MUT else "") + ": no label printed."); finish(1)

# ================================================================== words and labels (Part C)
C17c = json.load(open(os.path.join(EUC17D, "euc17_A2_results.json"))); C20c = json.load(open(os.path.join(EUC20D, "euc20_bins_results.json")))
COM = {g: {nm: C17c["labels"][g][nm]["corrected"] for nm in FOOTS} for g in ("R1", "R2 W_B", "R3")}
GATES = {}
def lab(gid, row, key, get, committed):
    GATES[gid] = dict(row=row, ft={})
    for nm in FOOTS:
        p_, f_, s_, a_ = get("memb_P", nm), get("memb_F", nm), get("memb_S", nm), get("adoptedE20", nm)
        flips = [k for k, x in (("F", f_), ("S", s_)) if x["word"] != p_["word"]]
        GATES[gid]["ft"][nm] = dict(committed=committed[nm], rge1_adopted=a_["word"], P=p_["word"], F=f_["word"], S=s_["word"],
                                    val={k: [x[key], x[key + "_lo"], x[key + "_hi"]] for k, x in (("EUC20", a_), ("P", p_), ("F", f_), ("S", s_))},
                                    label=("READING UNCHANGED" if p_["word"] == committed[nm] else "READING CHANGED") + (", FRAGILE" if flips else ", ROBUST"), flips=flips)
lab("G1", 39, "f25", lambda md, nm: RUN[md]["euc17"]["reread"]["primary"]["R1"]["stats"]["S_" + nm], COM["R1"])
lab("G4", 40, "f25", lambda md, nm: RUN[md]["euc17"]["reread"]["primary"]["R2 W_B"]["stats"]["S_" + nm], COM["R2 W_B"])
lab("G2", 39, "b_med", lambda md, nm: RUN[md]["R3"]["primary"][nm], COM["R3"])
lab("G5", 40, "f25", lambda md, nm: RUN[md]["euc20"]["reread"]["primary"]["secondary"]["S_" + nm], {nm: C20c["labels_G1"][nm]["corrected"] for nm in FOOTS})
P("\n| gate | row | footing | committed | RGE1 adopted (EUC20 membership) | membership P: value [lo, hi] | word P | F | S | label |")
P("|---|---|---|---|---|---|---|---|---|---|")
for gid, g in GATES.items():
    for nm in FOOTS:
        f = g["ft"][nm]; v = f["val"]["P"]
        P(f"| {gid} | {g['row']} | {nm} | {f['committed']} | {f['rge1_adopted']} | {v[0]:+.4f} [{v[1]:+.4f}, {v[2]:+.4f}] | {f['P']} | {f['F']} | {f['S']} | {f['label']} |")
G6 = {md: {nm: RUN[md]["G6"]["primary"][nm] for nm in FOOTS} for md in ("adoptedE20", "memb_P", "memb_F", "memb_S")}
for nm in FOOTS:
    P(f"  G6 {nm} (no word): share not supplied " + "; ".join(f"{md} {G6[md][nm]['share'][0]:.4f}, need more {G6[md][nm]['frac_need']:.3f}" for md in G6))
RES["gates"] = GATES; RES["G6"] = G6
RES["R3_per_variant"] = {md: {nm: RUN[md]["R3"]["primary"][nm] for nm in FOOTS} for md in ("adoptedE20", "memb_P", "memb_F", "memb_S")}
P("kappa = 1/2 and 5.41 FITTED. Rule 6 stays ADOPTED. Adopts nothing.")
finish(0)

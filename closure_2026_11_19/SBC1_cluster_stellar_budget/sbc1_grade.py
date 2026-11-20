#!/usr/bin/env python3
"""SBC1 grade (FROZEN_CRITERIA.md + AMENDMENTS.md): the record's chain with MEASURED per-cluster stellar masses in place of f* 0.034 / 0.0615.
Reuses, read-only: ESH1's grader (H key, as CAG1 does), CAG2's grader (LoCuSS / CCCP / CLASH / XXL), CAG5's grader (SPT x HST, eFEDS),
and this lane's record-grader cache (sbc1_record.py: KiDS keys, X-COP, groups, SPARC). Nothing is written outside this folder.
    python3 -I sbc1_grade.py             -> sbc1_results.json, sbc1.out
    python3 -I sbc1_grade.py --mutate    -> sbc1_results_MUTATE.json, sbc1_MUTATE.out   (every stellar mass x 10)
kappa = 1/2 and X FITTED; cold dark energy is a gravitating field component, never a particle; not theory closed."""
import os, sys, json, math, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import numpy as np
T0 = time.time()
MUT = "--mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""; XM = 10.0 if MUT else 1.0
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE)
sys.path.insert(0, HERE); import sbc1_stars as ST; sys.path.pop(0)
LOG = []; CHK = {}
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def check(n, ok, t): CHK[n] = bool(ok); P(f"{n} {'PASS' if ok else 'FAIL'}: {t}")
def ro_exec(path, cut, name):
    src = open(path).read(); src = src[:src.index(cut)]; argv = sys.argv; sys.argv = [path]
    ns = {"__file__": path, "__name__": name}; exec(compile(src, name, "exec"), ns); sys.argv = argv; return ns
RULES = {"primary": dict(rule="A22c", icl=0.07, imf=1.0, ups=0.75), "K18": dict(rule="K18", icl=0.0, imf=1.0, ups=0.75),
         "icl0": dict(rule="A22c", icl=0.0, imf=1.0, ups=0.75), "icl40": dict(rule="A22c", icl=0.40, imf=1.0, ups=0.75),
         "imf1.5": dict(rule="A22c", icl=0.07, imf=1.5, ups=0.75), "imf1.78": dict(rule="A22c", icl=0.07, imf=10 ** 0.25, ups=0.75),
         "ups0.60": dict(rule="A22c", icl=0.07, imf=1.0, ups=0.60), "ups0.95": dict(rule="A22c", icl=0.07, imf=1.0, ups=0.95)}
def mstar_rel(M, z, R):
    return (ST.mstar_a22(M, z, R["icl"], R["imf"]) if R["rule"] == "A22c" else ST.mstar_k18(M, R["imf"])) * XM
RES = dict(tag=TAG, checks=CHK, H={}, cag2={}, cag5={}, record={})
P(f"SBC1 grade{(' ' + TAG) if TAG else ''}: measured stellar masses in the record's chain; kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed")
# ====================================================================================== H: ESH1 H-Z combined L_out
ESHP = os.path.join(UP, "ESH1_erass1_independent_shear_outer", "esh1_grade.py")
E = ro_exec(ESHP, "RES = dict(tag=TAG", "esh1_ro")
BINS = ("H_z1", "H_z2", "H_z3")
def hz(fsfn, h, foot="canonical", gas="0"):
    gs = []
    for b in BINS:
        R, d, s = E["dset"](b)
        gs.append(E["grade"](R, d, s, E["stack"](E["ZB"][b], R, lambda c, r: E["model_formb"](c, r, fsfn(c), h, "B", foot=foot, gas=gas))))
    L = E["comb"](gs, "L"); return dict(L=L["v"], sL=L["s"], Z=L["Z"], word=E["word"](L["v"], L["Z"], L["s"]))
def fs_H(R, gasdex=0.005):
    def f(c):
        mg = c["MGAS500"] * 1e11 * 10 ** gasdex
        return 0.034 if mg <= 0 else mstar_rel(c["M500cat"] * 1e13, c["cat_z"], R) / mg
    return f
FSV = [fs_H(RULES["primary"])(c) for c in E["A63"] if c["MGAS500"] > 0]
P(f"\n== H (ESH1 H-Z combined, 1.9-3.05 Mpc). Per-cluster A22c f*: median {np.median(FSV):.3f} (16-84 {np.percentile(FSV, 16):.3f}-{np.percentile(FSV, 84):.3f}), n {len(FSV)}")
ST0 = json.load(open(os.path.join(UP, "ESH1_erass1_independent_shear_outer", "esh1_results.json")))["HZ_combined"]["formB"]
H = {}
for h in (0.672, 0.686):
    H[f"base|{h}"] = hz(lambda c: 0.034, h)
    for foot in ("canonical", "alt"):
        H[f"primary|{foot}|{h}"] = hz(fs_H(RULES["primary"]), h, foot)
for b in ("K18", "icl0", "icl40", "imf1.5", "imf1.78"):
    H[f"{b}|canonical|0.672"] = hz(fs_H(RULES[b]), 0.672)
H["primary|h0.686_only"] = H["primary|canonical|0.686"]
# reported: measured stars + CAG1 G1 gas normalisation (x 1.091 in place of x 10^0.005)
E["GASD"]["G1"] = math.log10(1.091) - 0.005
H["primary+G1|canonical|0.672"] = hz(fs_H(RULES["primary"], math.log10(1.091)), 0.672, gas="G1")
for k, v in H.items(): P(f"  {k:32s} L_out {v['L']:+.4f} +- {v['sL']:.4f} (Z {v['Z']:+.2f}) {v['word']}")
if not MUT:
    ka1b = abs(H["base|0.672"]["L"] - ST0["canonical|0.034|0.672"]["L"]["v"]) <= 0.001
    dK = H["base|0.672"]["L"] - H["K18|canonical|0.672"]["L"]
    check("KA1", ka1b and abs(dK - 0.073) <= 0.002, f"base {H['base|0.672']['L']:+.4f} vs ESH1 {ST0['canonical|0.034|0.672']['L']['v']:+.4f}; K18 Delta {dK:+.4f} vs CAG1 S1 +0.073")
kf = max(abs(H[f"primary|alt|{h}"]["L"] - H[f"primary|canonical|{h}"]["L"]) for h in (0.672, 0.686))
P(f"KF footings: max |L_alt - L_can| = {kf:.1e}"); CHK["KF"] = kf
RES["H"] = dict(cells=H, fs_median=float(np.median(FSV)), fs_p16=float(np.percentile(FSV, 16)), fs_p84=float(np.percentile(FSV, 84)))
# ====================================================================================== CAG2 samples
C2P = os.path.join(UP, "CAG2_per_cluster_lensing_amplitude", "cag2_grade.py")
D2 = ro_exec(C2P, "RES = dict(tag=TAG, sets={}, checks={})", "cag2_ro")
ORIG_FS = D2["fstar_of"]; CUR = {"R": RULES["primary"]}
def fs_c2(sname, c, mode, fs):
    if mode != "sbc": return ORIG_FS(sname, c, mode, fs)
    R = CUR["R"]
    if sname == "S1":
        if R["rule"] == "K18": return mstar_rel(c["M_lens"] * 1e14, c["z"], R) / (c["Mgas"] * 1e14)
        if c.get("LK") is None: return None
        return R["ups"] * c["LK"] * 1e12 * (1 + R["icl"]) * R["imf"] * XM / (c["Mgas"] * 1e14)
    if sname == "S2": return mstar_rel(c["M_lens"] * 1e14, c["z"], R) / (c["Mgas"] * 1e14)
    if sname == "S3": return mstar_rel(c["M500_U16"] * 1e14, c["z"], R) / (c["Mgas2500"] * D2["shape_ratio"](c["r2500X"], c["r500X"]) * 1e14)
    if sname == "S4": return mstar_rel(c["M500MT"] * 1e14, c["z"], R) / (c["Mgas"] * 1e14)
D2["fstar_of"] = fs_c2
C2S = json.load(open(os.path.join(UP, "CAG2_per_cluster_lensing_amplitude", "cag2_results.json")))["sets"]
SETS2 = {"S1": D2["S1"], "S2": D2["S2"], "S3": D2["S3"], "S4": D2["S4"]}; NAME2 = dict(S1="LoCuSS", S2="CCCP", S3="CLASH", S4="XXL")
def strip(d): return {k: v for k, v in d.items() if k not in ("boot", "Li", "sig", "ML", "MP")}
P("\n== CAG2 samples (L_S = log10 sum M_lens / sum M_pred at the paper's aperture)")
for sn, cls in SETS2.items():
    out = dict(base_word=C2S[sn]["word"], cells={}, brackets={}, lcdm={}, newton={})
    CUR["R"] = RULES["primary"]
    fsl = [fs_c2(sn, c, "sbc", 0) for c in cls]; fsl = [x for x in fsl if x is not None]
    out["fs_median"] = float(np.median(fsl))
    for h in (0.672, 0.686):
        for foot in ("canonical", "alt"):
            g = D2["sample_stat"](sn, cls, "B", 0.034, h, foot, mode="sbc"); g["word"] = D2["word"](g["L"], g["Z"], g["sL"]); out["cells"][f"{foot}|{h}"] = strip(g)
        g = D2["sample_stat"](sn, cls, "L", 0.034, h, mode="sbc"); g["word"] = D2["word"](g["L"], g["Z"], g["sL"]); out["lcdm"][str(h)] = strip(g)
        g = D2["sample_stat"](sn, cls, "N", 0.034, h, mode="sbc"); g["word"] = D2["word"](g["L"], g["Z"], g["sL"]); out["newton"][str(h)] = strip(g)
    if not MUT:
        for b in ("K18", "icl0", "icl40", "imf1.5", "imf1.78") + (("ups0.60", "ups0.95") if sn == "S1" else ()):
            CUR["R"] = RULES[b]; g = D2["sample_stat"](sn, cls, "B", 0.034, 0.672, mode="sbc"); g["word"] = D2["word"](g["L"], g["Z"], g["sL"]); out["brackets"][b] = strip(g)
        CUR["R"] = RULES["primary"]
    ws = sorted({v["word"] for v in out["cells"].values()}); out["word"] = ws[0] if len(ws) == 1 else "NO VERDICT (cells disagree): " + " / ".join(ws)
    base = C2S[sn]["cells"]["canonical|0.034|0.672"]["L"]
    P(f"  {sn} {NAME2[sn]} (n {len(cls)}): median f* {out['fs_median']:.3f}; base L_S {base:+.3f} ({C2S[sn]['word']}) -> measured "
      + "; ".join(f"{k} {v['L']:+.3f} +- {v['sL']:.3f} (Z {v['Z']:+.2f})" for k, v in out["cells"].items() if k.startswith("canonical")) + f" -> {out['word']}")
    if out["brackets"]: P("     brackets (canonical, h 0.672): " + "; ".join(f"{k} {v['L']:+.3f} (Z {v['Z']:+.2f}) {v['word']}" for k, v in out["brackets"].items()))
    P(f"     LCDM same-rules with measured stars: " + "; ".join(f"h {k} {v['L']:+.3f} (Z {v['Z']:+.2f}) {v['word']}" for k, v in out["lcdm"].items())
      + f" | Newton {out['newton']['0.672']['L']:+.3f}")
    RES["cag2"][sn] = out
if not MUT:
    g = D2["sample_stat"]("S1", D2["S1"], "B", 0.034, 0.672); gs = D2["sample_stat"]("S1", D2["S1"], "B", 0.034, 0.672, mode="stars")
    st = C2S["S1"]["brackets"]["canonical|0.034|0.672"]["formB"]["stars_measured"]["L"]
    check("KA2", abs(g["L"] - C2S["S1"]["cells"]["canonical|0.034|0.672"]["L"]) <= 0.001 and abs(gs["L"] - st) <= 0.001,
          f"LoCuSS base {g['L']:+.4f} vs stored {C2S['S1']['cells']['canonical|0.034|0.672']['L']:+.4f}; CAG2 stars bracket {gs['L']:+.4f} vs {st:+.4f}")
# ====================================================================================== CAG5: SPT x HST (C18) and eFEDS (A22c)
C5P = os.path.join(UP, "CAG5_efeds_spt_lensing_amplitude", "cag5_grade.py")
D5 = ro_exec(C5P, "RES = dict(tag=TAG, checks=CHK)", "cag5_ro"); _t5 = open(C5P).read()
for a_, b_ in (("MPIV = ", 'P("\\n== E1 eFEDS'), ("def s1_eval", "S1R = {}")):   # definitions only (no E1 / S1 runs)
    exec(compile(_t5[_t5.index(a_):_t5.index(b_)], "cag5_ro_defs", "exec"), D5)
SP = json.load(open(os.path.join(UP, "CAG5_efeds_spt_lensing_amplitude", "cag5_spt.json"))); S5 = []
for n in SP["matched"]:
    s = SP["schrabback"][n]; c = SP["chiu2018"][n]; tab = "T7" if "T7" in s else "T9"
    S5.append(dict(name=n, z=c["z"], M500SZ=c["M500"], MICM=c["MICM"], Mstar=c["Mstar"], R500_arcmin=c["R500_arcmin"], tab=tab,
                   MWL=s[tab]["M500"] * 1e14, sMWL=s[tab]["sM500"] * 1e14, MWL_T8=(s["T8"]["M500"] * 1e14 if "T8" in s else None),
                   B=(0.5, 1.5) if tab == "T7" else (0.5, 0.9)))
MEDR = float(np.median([c["Mstar"] / c["MICM"] for c in S5 if c["Mstar"]]))
def fs_spt(c, R):
    if R["rule"] == "K18": return mstar_rel(c["M500SZ"], c["z"], R) / c["MICM"]
    r = (c["Mstar"] / c["MICM"]) if c["Mstar"] else MEDR
    return r * (1 + R["icl"]) * R["imf"] * XM
C5S = json.load(open(os.path.join(UP, "CAG5_efeds_spt_lensing_amplitude", "cag5_results.json")))
P("\n== CAG5 S1 SPT x HST (13; Chiu+18 per-cluster M_star x (1 + f_ICL))")
o5 = dict(base_word=C5S["S1"]["words"]["all"]["word"], cells={}, brackets={})
o5["fs_median"] = float(np.median([fs_spt(c, RULES["primary"]) for c in S5]))
for h in (0.672, 0.686):
    for foot in ("canonical", "alt"):
        r = D5["sample"](S5, [D5["s1_eval"](c, fs_spt(c, RULES["primary"]), h, foot) for c in S5], "B"); o5["cells"][f"{foot}|{h}"] = r
    o5.setdefault("lcdm", {})[str(h)] = D5["sample"](S5, [D5["s1_eval"](c, fs_spt(c, RULES["primary"]), h) for c in S5], "LCDM")
if not MUT:
    for b in ("K18", "icl0", "icl40", "imf1.5", "imf1.78"):
        o5["brackets"][b] = D5["sample"](S5, [D5["s1_eval"](c, fs_spt(c, RULES[b]), 0.672) for c in S5], "B")
    r0 = D5["sample"](S5, [D5["s1_eval"](c, 0.034, 0.672) for c in S5], "B")
    check("KA3", abs(r0["L"] - C5S["S1"]["words"]["all"]["cells"]["canonical|0.034|0.672"]["L"]) <= 0.001, f"SPT base {r0['L']:+.4f} vs CAG5 stored {C5S['S1']['words']['all']['cells']['canonical|0.034|0.672']['L']:+.4f}")
ws = sorted({v["word"] for v in o5["cells"].values()}); o5["word"] = ws[0] if len(ws) == 1 else "NO VERDICT (cells disagree): " + " / ".join(ws)
P(f"  median f* {o5['fs_median']:.3f}; base {C5S['S1']['words']['all']['cells']['canonical|0.034|0.672']['L']:+.3f} ({o5['base_word']}) -> "
  + "; ".join(f"{k} {v['L']:+.3f} +- {v['s']:.3f} (Z {v['Z']:+.2f})" for k, v in o5["cells"].items() if k.startswith("canonical")) + f" -> {o5['word']}")
if o5["brackets"]: P("     brackets: " + "; ".join(f"{k} {v['L']:+.3f} {v['word']}" for k, v in o5["brackets"].items()))
P("     LCDM same-rules: " + "; ".join(f"h {k} {v['L']:+.3f} {v['word']}" for k, v in o5["lcdm"].items()))
RES["cag5"]["SPT"] = o5
P("\n== CAG5 E1 eFEDS relation level (A22c stars)")
G0 = D5["G0"]
for M, z in ((2e14, 0.35), (5e13, 0.35)):
    mg0 = D5["Mg_rel"](M, z, G0["Ag"], G0["Bg"], G0["gg"], G0["dg"]); key = f"{M:.0e}|{z}"; oe = dict(base_word=C5S["E1"]["words"][key]["word"], cells={})
    for nm, R in (("primary", RULES["primary"]),) + ((("K18", RULES["K18"]), ("imf1.78", RULES["imf1.78"])) if not MUT else ()):
        fs = mstar_rel(M, z, R) / mg0
        for h in ((0.672, 0.686) if nm == "primary" else (0.672,)):
            c = D5["e1_cell"](M, z, fs, h)["B"]; oe["cells"][f"{nm}|{h}"] = dict(L=c["L"], s=c["s"], Z=c["L"] / c["s"], word=D5["word"](c["L"], c["L"] / c["s"], c["s"]), fs=fs)
    ws = sorted({v["word"] for k, v in oe["cells"].items() if k.startswith("primary")}); oe["word"] = ws[0] if len(ws) == 1 else "NO VERDICT (cells disagree)"
    P(f"  {key}: base {min(C5S['E1']['words'][key]['L']):+.3f} to {max(C5S['E1']['words'][key]['L']):+.3f} ({oe['base_word']}) -> " + "; ".join(f"{k} f* {v['fs']:.3f} L {v['L']:+.3f} +- {v['s']:.3f} {v['word']}" for k, v in oe["cells"].items()))
    RES["cag5"][f"E1|{key}"] = oe
# ====================================================================================== record grader (cache from sbc1_record.py)
SJ = json.load(open(os.path.join(HERE, "sbc1_stars.json")))
CJ = os.path.join(HERE, "cache_jobs"); GRID = ["0.034", "0.0615", "0.10", "0.15", "0.20", "0.30", "0.45", "0.60", "0.80"]
JOBS = {float(g): json.load(open(os.path.join(CJ, f"BASE_{g}.json"))) for g in GRID if os.path.exists(os.path.join(CJ, f"BASE_{g}.json"))}
XS = sorted(JOBS); LX = np.log10(1 + np.array(XS))
def interp(fs, getter):
    v = np.array([getter(JOBS[x]) for x in XS]); ext = fs < XS[0] or fs > XS[-1]
    return float(np.interp(math.log10(1 + fs), LX, v)), ext
FEET = ("canonical", "alt"); HH = ("h0672", "h0686")
KEYS = list(JOBS[0.034]["cells"]["canonical"]["h0672"].keys())
if not MUT:
    c3 = json.load(open(os.path.join(UP, "CAG3_form_b_cluster_amplitude_diagnosis", "cache_jobs", "BASE_0.034.json")))
    c3b = json.load(open(os.path.join(UP, "CAG3_form_b_cluster_amplitude_diagnosis", "cache_jobs", "BASE_0.0615.json")))
    d1 = max(abs(JOBS[0.034]["cells"][f][h][k]["Z"] - c3["cells"][f][h][k]["Z"]) for f in FEET for h in HH for k in KEYS)
    d2 = max(abs(JOBS[0.0615]["cells"][f][h][k]["Z"] - c3b["cells"][f][h][k]["Z"]) for f in FEET for h in HH for k in KEYS)
    dx = max(abs(JOBS[x]["xcop"][f]["mean"] - c["xcop"][f]["mean"]) for x, c in ((0.034, c3), (0.0615, c3b)) for f in FEET)
    check("KA4", d1 <= 0.005 and d2 <= 0.005 and dx <= 0.001, f"record grader vs CAG3 cache: max |dZ| {d1:.1e} (0.034) / {d2:.1e} (0.0615); X-COP mean max |d| {dx:.1e}")
BASEPASS = [k for k in KEYS if all(abs(JOBS[x]["cells"][f][h][k]["Z"]) <= 2 for x in (0.034, 0.0615) for f in FEET for h in HH)]
gz = {x: JOBS[x]["groups"]["canonical"]["Z"] for x in XS}; P(f"\n== record grader: groups Z by f*: " + ", ".join(f"{x} {v:+.3f}" for x, v in gz.items()))
sp0 = json.dumps(JOBS[0.034]["sparc"], sort_keys=True); spd = [x for x in XS if json.dumps(JOBS[x]["sparc"], sort_keys=True) != sp0]
P(f"   SPARC output differs from the 0.034 job at f*: {spd if spd else 'none'}; base-passing KiDS keys: {BASEPASS}")
def record_read(fk, fx, ftag):
    """fk: f* for the KiDS keys and groups; fx: f* for X-COP."""
    o = dict(fk=fk, fx=fx, keys={}, xcop={}, groups={}, breaks=[], ext=False)
    for f in FEET:
        for h in HH:
            for k in KEYS:
                z, e = interp(fk, lambda J: J["cells"][f][h][k]["Z"]); o["keys"][f"{f}|{h}|{k}"] = z; o["ext"] |= e
                if k in BASEPASS and abs(z) > 2: o["breaks"].append(f"{k} ({f}, {h}, Z {z:+.2f})")
        mx, e1 = interp(fx, lambda J: J["xcop"][f]["mean"]); rx, e2 = interp(fx, lambda J: J["xcop"][f]["rms"]); o["ext"] |= e1 or e2
        o["xcop"][f] = dict(mean=mx, rms=rx)
        if abs(mx) > 0.05 or rx > 0.10: o["breaks"].append(f"X-COP ({f}, mean {mx:+.3f}, rms {rx:.3f})")
        gzz, _ = interp(fk, lambda J: J["groups"][f]["Z"]); o["groups"][f] = gzz
        if abs(gzz) > 2: o["breaks"].append(f"groups ({f})")
    if spd: o["breaks"].append("SPARC")
    return o
KD = SJ["kids"]; XM_ = SJ["xcop"]["med"]
fk0 = KD["A22c"]["med"] * XM; fx0 = XM_["fs_primary"][0] * XM
REC = {"primary": record_read(fk0, fx0, "primary")}
if not MUT:
    REC["K18"] = record_read(KD["K18"]["med"], XM_["fs_K18rel"][0], "K18")
    REC["icl0"] = record_read(KD["A22_icl0"]["med"], XM_["fs_A22_icl0"][0], "icl0")
    REC["icl40"] = record_read(KD["A22_icl40"]["med"], XM_["fs_A22_icl40"][0], "icl40")
    REC["imf1.5"] = record_read(fk0 * 1.5, fx0 * 1.5, "imf1.5"); REC["imf1.78"] = record_read(fk0 * 10 ** 0.25, fx0 * 10 ** 0.25, "imf1.78")
    REC["XCOPfiles"] = record_read(fk0, XM_["fs_XC"][0], "XC")
    REC["M3_heavy_tercile"] = record_read(KD["A22c"]["terc"][2], fx0, "terc")
    REC["KiDS_light_tercile"] = record_read(KD["A22c"]["terc"][0], fx0, "terc")
for k, o in REC.items():
    kk = o["keys"]
    P(f"  {k:18s} f*_KiDS {o['fk']:.3f} f*_XCOP {o['fx']:.3f}{' [EXTRAPOLATED]' if o['ext'] else ''}: G-OUT-M3 {kk['canonical|h0672|G-OUT-M3']:+.2f}/{kk['canonical|h0686|G-OUT-M3']:+.2f} "
      f"Mall {kk['canonical|h0672|G-OUT-Mall']:+.2f} MID T1 {kk['canonical|h0672|G-MID-T1']:+.2f} T2 {kk['canonical|h0672|G-MID-T2']:+.2f} T3 {kk['canonical|h0672|G-MID-T3']:+.2f}/{kk['canonical|h0686|G-MID-T3']:+.2f} "
      f"b {kk['canonical|h0672|G-MID-b']:+.2f} IN-all {kk['canonical|h0672|G-IN-all']:+.2f} IN-Mall {kk['canonical|h0672|G-IN-Mall']:+.2f} | X-COP mean {o['xcop']['canonical']['mean']:+.4f} rms {o['xcop']['canonical']['rms']:.4f} "
      f"| groups {o['groups']['canonical']:+.2f} | breaks {o['breaks'] if o['breaks'] else 'none'}")
    nf = sum(1 for f in FEET for h in HH for kx in KEYS if abs(kk[f"{f}|{h}|{kx}"]) > 2)
    P(f"     KiDS keys over |Z| 2 (of 60 = 15 x 2 h x 2 footings): {nf}; list h0672 can: " + ", ".join(kx for kx in KEYS if abs(kk[f'canonical|h0672|{kx}']) > 2))
RES["record"] = dict(REC=REC, basepass=BASEPASS, groups_by_fs=gz, sparc_diff=spd)
# ====================================================================================== words
def sample_flags(o):
    """(breaks, strains) for a sample whose base word is PASSES."""
    if o["base_word"] != "PASSES": return [], []
    ws = [v["word"] for v in o["cells"].values()]
    br = any(w in ("STILL FAILS", "FAILS LOW") for w in ws); st = any(w.startswith("NO VERDICT (over 2") for w in ws)
    return br, st
def headline(Hc):
    allp = all(Hc[k]["word"] == "PASSES" for k in Hc)
    red = H["base|0.672"]["L"] - Hc["canonical|0.672"]["L"]
    return "CLOSES" if allp else ("PARTLY" if red >= 0.03 else "NO CHANGE"), red
Hc0 = {f"{f}|{h}": H[f"primary|{f}|{h}"] for f in FEET for h in (0.672, 0.686)}
W0, RED = headline(Hc0)
BRK, STR = [], []
for sn, o in RES["cag2"].items():
    b, s = sample_flags(o)
    if b: BRK.append(NAME2[sn])
    elif s: STR.append(NAME2[sn])
b, s = sample_flags(RES["cag5"]["SPT"])
if b: BRK.append("SPT")
elif s: STR.append("SPT")
BRK += [x.split(" (")[0] for x in REC["primary"]["breaks"]]; BRK = sorted(set(BRK))
WORD = W0 + (f"; BREAKS {', '.join(BRK)}" if BRK else "") + (f" [STRAINS {', '.join(STR)}]" if STR else "")
# FRAGILE: brackets change the headline word or the BREAKS set
FR = {}
if not MUT:
    for b in ("K18", "icl0", "icl40", "imf1.5", "imf1.78"):
        Hb = {"canonical|0.672": H[f"{b}|canonical|0.672"]}
        wb = "CLOSES" if Hb["canonical|0.672"]["word"] == "PASSES" else ("PARTLY" if H["base|0.672"]["L"] - Hb["canonical|0.672"]["L"] >= 0.03 else "NO CHANGE")
        bb = []
        for sn, o in RES["cag2"].items():
            if o["base_word"] == "PASSES" and o["brackets"][b]["word"] in ("STILL FAILS", "FAILS LOW"): bb.append(NAME2[sn])
        if o5["base_word"] == "PASSES" and o5["brackets"][b]["word"] in ("STILL FAILS", "FAILS LOW"): bb.append("SPT")
        bb += [x.split(" (")[0] for x in REC[b]["breaks"]]; bb = sorted(set(bb))
        if wb != W0 or bb != BRK: FR[b] = f"{wb}" + (f"; BREAKS {', '.join(bb)}" if bb else "; no BREAKS")
    for b in ("ups0.60", "ups0.95"):
        if RES["cag2"]["S1"]["brackets"][b]["word"] in ("STILL FAILS", "FAILS LOW") and "LoCuSS" not in BRK: FR[b] = "BREAKS LoCuSS"
    wh = "CLOSES" if H["primary|canonical|0.686"]["word"] == "PASSES" else ("PARTLY" if H["base|0.686"]["L"] - H["primary|canonical|0.686"]["L"] >= 0.03 else "NO CHANGE")
    if wh != W0: FR["h0.686"] = wh
    if REC["XCOPfiles"]["breaks"] != REC["primary"]["breaks"]: FR["X-COP files' stars"] = str(REC["XCOPfiles"]["breaks"])
P(f"\n== WORD: {WORD}{' [FRAGILE: ' + '; '.join(f'{k} -> {v}' for k, v in FR.items()) + ']' if FR else ''}")
P(f"   H: base {H['base|0.672']['L']:+.4f} -> measured {H['primary|canonical|0.672']['L']:+.4f} +- {H['primary|canonical|0.672']['sL']:.4f} (reduction {RED:+.4f} dex)")
RES.update(word=WORD, headline=W0, reduction=RED, breaks=BRK, strains=STR, fragile=FR)
if MUT:
    try:
        R0 = json.load(open(os.path.join(HERE, "sbc1_results.json")))
        dH = H["primary|canonical|0.672"]["L"] - R0["H"]["cells"]["primary|canonical|0.672"]["L"]
        dS = RES["cag2"]["S1"]["cells"]["canonical|0.672"]["L"] - R0["cag2"]["S1"]["cells"]["canonical|0.672"]["L"]
        bites = abs(dH) > 0.05 and abs(dS) > 0.05; RES["mutate"] = dict(dH=dH, dLoCuSS=dS, bites=bites)
        P(f"MUTATE (stars x 10): H moves {dH:+.4f}, LoCuSS L_S moves {dS:+.4f} -> {'BITES' if bites else 'DOES NOT BITE'}")
    except FileNotFoundError: P("MUTATE: run the central grade first")
RES["runtime_s"] = time.time() - T0
json.dump(RES, open(os.path.join(HERE, f"sbc1_results{TAG}.json"), "w"), indent=1, default=lambda x: float(x) if np.isscalar(x) else str(x))
open(os.path.join(HERE, f"sbc1{TAG}.out"), "w").write("\n".join(LOG) + "\n")
P(f"runtime {time.time() - T0:.1f} s")

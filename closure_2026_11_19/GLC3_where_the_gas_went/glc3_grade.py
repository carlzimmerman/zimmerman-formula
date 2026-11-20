#!/usr/bin/env python3
"""GLC3 grade (FROZEN_CRITERIA.md + AMENDMENTS.md): form B with the measured outskirts gas (glc3_gas.py, M1, NOT ADOPTED) in place of
the record's beta-model extension beyond R500. Reading R2 = the record's own charge layout (X_nat x baryons inside the fair-share R2);
reading K2 = CAG3's K2 rule (charge at r_ta). Record stars and SBC1 measured stars, both footings, both h. Graders read only:
ESH1 (HSC), CAG2 (LoCuSS / CCCP / CLASH / XXL), CAG5 (SPT x HST, eFEDS), the record grader via this lane's cache (glc3_record.py).
The structure follows K2S1's k2s1_grade.py (words, star rules, base). Nothing is written outside this folder.
    python3 -I glc3_grade.py      -> glc3_results.json, glc3.out
kappa = 1/2 and X FITTED; cold dark energy is a gravitating field component, never a particle; not theory closed."""
import os, sys, json, math, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE)
C3 = os.path.join(UP, "CAG3_form_b_cluster_amplitude_diagnosis"); SB = os.path.join(UP, "SBC1_cluster_stellar_budget")
sys.path.insert(0, SB); import sbc1_stars as ST; sys.path.pop(0)
sys.path.insert(0, HERE); import glc3_gas as GG; sys.path.pop(0)
RULESRC = open(os.path.join(C3, "cag3_rules.py")).read()
AN = json.load(open(os.path.join(HERE, "glc3_anchors.json")))["anchors"]
LOG = []; CHK = {}
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def check(n, ok, t): CHK[n] = bool(ok); P(f"{n} {'PASS' if ok else 'FAIL'}: {t}")
def ro_exec(path, cut, name):
    src = open(path).read(); src = src[:src.index(cut)]; argv = sys.argv; sys.argv = [path]
    ns = {"__file__": path, "__name__": name}; exec(compile(src, name, "exec"), ns); sys.argv = argv; return ns
RULES = {"primary": dict(rule="A22c", icl=0.07, imf=1.0, ups=0.75), "K18": dict(rule="K18", icl=0.0, imf=1.0, ups=0.75),
         "icl0": dict(rule="A22c", icl=0.0, imf=1.0, ups=0.75), "icl40": dict(rule="A22c", icl=0.40, imf=1.0, ups=0.75),
         "imf1.5": dict(rule="A22c", icl=0.07, imf=1.5, ups=0.75), "imf1.78": dict(rule="A22c", icl=0.07, imf=10 ** 0.25, ups=0.75)}
BRK4 = ("icl0", "icl40", "imf1.5", "imf1.78")
def mstar_rel(M, z, R): return ST.mstar_a22(M, z, R["icl"], R["imf"]) if R["rule"] == "A22c" else ST.mstar_k18(M, R["imf"])
FEET = ("canonical", "alt"); HS = (0.672, 0.686)
P("GLC3 grade: measured outskirts gas (M1, NOT ADOPTED), readings R2 and K2; kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed")
# ---------------------------------------------------------------------------------------------- graders (read only), gas install, K2 hook
E = ro_exec(os.path.join(UP, "ESH1_erass1_independent_shear_outer", "esh1_grade.py"), "RES = dict(tag=TAG", "esh1_ro")
D2 = ro_exec(os.path.join(UP, "CAG2_per_cluster_lensing_amplitude", "cag2_grade.py"), "RES = dict(tag=TAG, sets={}, checks={})", "cag2_ro")
C5P = os.path.join(UP, "CAG5_efeds_spt_lensing_amplitude", "cag5_grade.py")
D5 = ro_exec(C5P, "RES = dict(tag=TAG, checks=CHK)", "cag5_ro"); _t5 = open(C5P).read()
for a_, b_ in (("MPIV = ", 'P("\\n== E1 eFEDS'), ("def s1_eval", "S1R = {}")):   # definitions only (as SBC1 / K2S1)
    exec(compile(_t5[_t5.index(a_):_t5.index(b_)], "cag5_ro_defs", "exec"), D5)
NSS = {"E": E["NS"], "D2": D2["NS"], "D5": D5["NS"]}; NZS = {"E": E["NZ"], "D2": D2["NZ"], "D5": D5["NZ"]}
ORIG_EXT = {k: v["_gc2_ext"] for k, v in NSS.items()}; ORIG = {k: v["zn1_fn"] for k, v in NZS.items()}
for k, ns in NSS.items(): GG.install(ns, dict(mode="off"))
def make_apply(nk, cfg):
    W = dict(NZS[nk]); W["zn1_fn"] = ORIG[nk]; W["CAG_CFG"] = cfg; exec(RULESRC, W); return W
HOOKW = {nk: make_apply(nk, {"mode": "K2"}) for nk in NZS}
GAS = {"rec": None, "off": dict(mode="off"), "M1": dict(mode="M1", anch=AN["primary"]), "MUT": dict(mode="M1", anch=AN["primary"], mut=True),
       **{v: dict(mode="M1", anch=AN[v]) for v in ("P24", "CL", "UP", "DN")}}
def set_mode(gas, k2=False):
    E["_FB"].clear(); D2["_C"].clear()
    for nk, ns in NSS.items():
        if GAS[gas] is None: ns["_gc2_ext"] = ORIG_EXT[nk]
        else: GG.install(ns, GAS[gas])
        NZ = NZS[nk]
        if not k2: NZ["zn1_fn"] = ORIG[nk]; continue
        W = HOOKW[nk]
        def hooked(foot, tag, pp, z, W=W, o=ORIG[nk]):
            f = o(foot, tag, pp, z); g = W["cag_apply"](f, foot, pp, z); W["CAG_STAT"].clear(); return g
        NZ["zn1_fn"] = hooked
MODES = {"base": ("rec", False), "off": ("off", False), "R2M1": ("M1", False), "K2M1": ("M1", True), "R2MUT": ("MUT", False), "K2MUT": ("MUT", True),
         "K2rec": ("rec", True), **{f"R2{v}": (v, False) for v in ("P24", "CL", "UP", "DN")}}
def mode(m): set_mode(*MODES[m])
# ---------------------------------------------------------------------------------------------- HSC
BINS = ("H_z1", "H_z2", "H_z3"); DATA = {s: E["dset"](s) for s in BINS + ("H_all63",)}; CLS = dict(E["ZB"]); CLS["H_all63"] = E["A63"]
def hz(fsfn, h, foot="canonical", ha=False):
    gs = []
    for b in BINS:
        R, d, s = DATA[b]; gs.append(E["grade"](R, d, s, E["stack"](CLS[b], R, lambda c, r: E["model_formb"](c, r, fsfn(c), h, "B", foot=foot, gas="0"))))
    L = E["comb"](gs, "L"); A = E["comb"](gs, "A"); An = E["comb"]([dict(out=x["anc"]) for x in gs], "L"); w = lambda x: E["word"](x["v"], x["Z"], x["s"])
    o = dict(L=L["v"], sL=L["s"], Z=L["Z"], word=w(L), Lanc=An["v"], sLanc=An["s"], Zanc=An["Z"], word_anc=w(An), A=A["v"], sA=A["s"], ZA=A["Z"], word_A=w(A))
    if ha:
        R, d, s = DATA["H_all63"]; g = E["grade"](R, d, s, E["stack"](CLS["H_all63"], R, lambda c, r: E["model_formb"](c, r, fsfn(c), h, "B", foot=foot, gas="0")))
        o.update(HA_L=g["out"]["L"], HA_Z=g["out"]["Z"], HA_word=E["word"](g["out"]["L"], g["out"]["Z"], g["out"]["sL"]))
    return o
def fs_H(R, gasdex=0.005):
    def f(c):
        mg = c["MGAS500"] * 1e11 * 10 ** gasdex
        return 0.034 if mg <= 0 else mstar_rel(c["M500cat"] * 1e13, c["cat_z"], R) / mg
    return f
FSC = lambda v: (lambda c: v)
H = {}
P("\n== HSC (ESH1 H-Z combined L_out 1.9-3.05 Mpc, L_anc 0.5-1.4 Mpc, shape A; H-A all 63)")
mode("base"); H["base|0.034|canonical|0.672"] = hz(FSC(0.034), 0.672)
for foot in FEET:
    for h in HS: H[f"base|primary|{foot}|{h}"] = hz(fs_H(RULES["primary"]), h, foot)
for h in HS:
    for b in BRK4 + ("K18",): H[f"base|{b}|canonical|{h}"] = hz(fs_H(RULES[b]), h)
mode("off"); H["off|0.034|canonical|0.672"] = hz(FSC(0.034), 0.672)
for m in ("R2M1", "K2M1"):
    mode(m)
    for fs in (0.034, 0.0615):
        for h in HS: H[f"{m}|{fs}|canonical|{h}"] = hz(FSC(fs), h)
    for foot in FEET:
        for h in HS: H[f"{m}|primary|{foot}|{h}"] = hz(fs_H(RULES["primary"]), h, foot, ha=True)
    for h in HS:
        for b in BRK4 + ("K18",): H[f"{m}|{b}|canonical|{h}"] = hz(fs_H(RULES[b]), h)
for m in ("R2MUT", "K2MUT", "K2rec") + tuple(f"R2{v}" for v in ("P24", "CL", "UP", "DN")):
    mode(m)
    for foot in FEET:
        for h in HS: H[f"{m}|primary|{foot}|{h}"] = hz(fs_H(RULES["primary"]), h, foot)
    if m.startswith("R2") and m != "R2MUT":
        for h in HS: H[f"{m}|0.034|canonical|{h}"] = hz(FSC(0.034), h)
for k, v in H.items():
    P(f"  {k:36s} L_out {v['L']:+.4f} +- {v['sL']:.4f} (Z {v['Z']:+.2f}) {v['word']:24s} L_anc {v['Lanc']:+.4f} (Z {v['Zanc']:+.2f}) {v['word_anc']:24s} A {v['A']:+.3f} (Z {v['ZA']:+.2f}) {v['word_A']}"
      + (f" | H-A L_out {v['HA_L']:+.3f} (Z {v['HA_Z']:+.2f}) {v['HA_word']}" if "HA_L" in v else ""))
ESR = json.load(open(os.path.join(UP, "ESH1_erass1_independent_shear_outer", "esh1_results.json")))["HZ_combined"]["formB"]
SBR = json.load(open(os.path.join(SB, "sbc1_results.json")))
ka1 = abs(H["off|0.034|canonical|0.672"]["L"] - ESR["canonical|0.034|0.672"]["L"]["v"]); ka1b = abs(H["base|0.034|canonical|0.672"]["L"] - H["off|0.034|canonical|0.672"]["L"])
check("KA1", ka1 <= 1e-6 and ka1b <= 1e-12, f"mode off vs ESH1 +{ESR['canonical|0.034|0.672']['L']['v']:.4f}: |d| {ka1:.1e}; off vs unhooked record |d| {ka1b:.1e}")
K2S = json.load(open(os.path.join(UP, "K2S1_k2_with_measured_stars", "k2s1_results.json")))
kk2 = abs(H["K2rec|primary|canonical|0.672"]["L"] - K2S["H"]["K2|primary|canonical|0.672"]["L"])
P(f"  reported: K2 hook with the record gas vs K2S1 (primary, canonical, h 0.672) |d L_out| {kk2:.1e}")
KA2 = {"H": abs(H["base|primary|canonical|0.672"]["L"] - SBR["H"]["cells"]["primary|canonical|0.672"]["L"])}
# ---------------------------------------------------------------------------------------------- CAG2 samples
ORIG_FS = D2["fstar_of"]; CUR = {"R": RULES["primary"]}
def fs_c2(sname, c, mo, fs):
    if mo != "sbc": return ORIG_FS(sname, c, mo, fs)
    R = CUR["R"]
    if sname == "S1":
        if R["rule"] == "K18": return mstar_rel(c["M_lens"] * 1e14, c["z"], R) / (c["Mgas"] * 1e14)
        if c.get("LK") is None: return None
        return R["ups"] * c["LK"] * 1e12 * (1 + R["icl"]) * R["imf"] / (c["Mgas"] * 1e14)
    if sname == "S2": return mstar_rel(c["M_lens"] * 1e14, c["z"], R) / (c["Mgas"] * 1e14)
    if sname == "S3": return mstar_rel(c["M500_U16"] * 1e14, c["z"], R) / (c["Mgas2500"] * D2["shape_ratio"](c["r2500X"], c["r500X"]) * 1e14)
    if sname == "S4": return mstar_rel(c["M500MT"] * 1e14, c["z"], R) / (c["Mgas"] * 1e14)
D2["fstar_of"] = fs_c2
C2S = json.load(open(os.path.join(UP, "CAG2_per_cluster_lensing_amplitude", "cag2_results.json")))["sets"]
SETS2 = {"S1": D2["S1"], "S2": D2["S2"], "S3": D2["S3"], "S4": D2["S4"]}; NAME = dict(S1="LoCuSS", S2="CCCP", S3="CLASH", S4="XXL")
def st2(sn, h, foot="canonical", R="primary", fs=None):
    CUR["R"] = RULES[R]
    g = D2["sample_stat"](sn, SETS2[sn], "B", fs if fs else 0.034, h, foot, mode="chain" if fs else "sbc")
    return dict(L=g["L"], sL=g["sL"], Z=g["Z"], word=D2["word"](g["L"], g["Z"], g["sL"]))
S2R = {}
P("\n== CAG2 samples (L_S = log10 sum M_lens / sum M_pred)")
for sn in SETS2:
    o = {}
    mode("base"); o["base|primary|canonical|0.672"] = st2(sn, 0.672); o["base|0.034|canonical|0.672"] = st2(sn, 0.672, fs=0.034)
    mode("off"); o["off|0.034|canonical|0.672"] = st2(sn, 0.672, fs=0.034)
    for m in ("R2M1", "K2M1"):
        mode(m)
        for fs in (0.034, 0.0615): o[f"{m}|{fs}|canonical|0.672"] = st2(sn, 0.672, fs=fs)
        for foot in FEET:
            for h in HS: o[f"{m}|primary|{foot}|{h}"] = st2(sn, h, foot)
        for h in HS:
            for b in BRK4 + ("K18",): o[f"{m}|{b}|canonical|{h}"] = st2(sn, h, R=b)
    for m in ("R2MUT", "K2MUT") + tuple(f"R2{v}" for v in ("P24", "CL", "UP", "DN")):
        mode(m)
        for foot in FEET:
            for h in HS: o[f"{m}|primary|{foot}|{h}"] = st2(sn, h, foot)
    S2R[sn] = o
    for k, v in o.items(): P(f"  {NAME[sn]:6s} {k:32s} L_S {v['L']:+.4f} +- {v['sL']:.4f} (Z {v['Z']:+.2f}) {v['word']}")
    KA2[NAME[sn]] = abs(o["base|primary|canonical|0.672"]["L"] - SBR["cag2"][sn]["cells"]["canonical|0.672"]["L"])
ka2c = abs(S2R["S1"]["off|0.034|canonical|0.672"]["L"] - C2S["S1"]["cells"]["canonical|0.034|0.672"]["L"]) if "cells" in C2S["S1"] and "canonical|0.034|0.672" in C2S["S1"]["cells"] else abs(S2R["S1"]["off|0.034|canonical|0.672"]["L"] - S2R["S1"]["base|0.034|canonical|0.672"]["L"])
# ---------------------------------------------------------------------------------------------- CAG5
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
    return r * (1 + R["icl"]) * R["imf"]
def spt(h, foot="canonical", R="primary", fs=None):
    r = D5["sample"](S5, [D5["s1_eval"](c, fs if fs else fs_spt(c, RULES[R]), h, foot) for c in S5], "B")
    return dict(L=r["L"], sL=r["s"], Z=r["Z"], word=r["word"])
def runset(fn, o):
    mode("base"); o["base|primary|canonical|0.672"] = fn(0.672)
    for m in ("R2M1", "K2M1"):
        mode(m); o[f"{m}|0.034|canonical|0.672"] = fn(0.672, fs=0.034)
        for foot in FEET:
            for h in HS: o[f"{m}|primary|{foot}|{h}"] = fn(h, foot)
        for h in HS:
            for b in BRK4 + ("K18",): o[f"{m}|{b}|canonical|{h}"] = fn(h, R=b)
    for m in ("R2MUT", "K2MUT") + tuple(f"R2{v}" for v in ("P24", "CL", "UP", "DN")):
        mode(m)
        for foot in FEET:
            for h in HS: o[f"{m}|primary|{foot}|{h}"] = fn(h, foot)
    return o
P("\n== CAG5 SPT x HST (13)")
S5R = runset(spt, {})
for k, v in S5R.items(): P(f"  SPT    {k:32s} L_S {v['L']:+.4f} +- {v['sL']:.4f} (Z {v['Z']:+.2f}) {v['word']}")
KA2["SPT"] = abs(S5R["base|primary|canonical|0.672"]["L"] - SBR["cag5"]["SPT"]["cells"]["canonical|0.672"]["L"])
P("\n== CAG5 eFEDS relation level (A22c stars at the pivot)")
G0 = D5["G0"]; EFR = {}
for M, z in ((2e14, 0.35), (5e13, 0.35)):
    key = f"{M:.0e}|{z}"; mg0 = D5["Mg_rel"](M, z, G0["Ag"], G0["Bg"], G0["gg"], G0["dg"])
    def ef(h, foot="canonical", R="primary", fs=None, M=M, z=z, mg0=mg0):
        f_ = fs if fs else mstar_rel(M, z, RULES[R]) / mg0; c = D5["e1_cell"](M, z, f_, h, foot)["B"]
        return dict(L=c["L"], sL=c["s"], Z=c["L"] / c["s"], word=D5["word"](c["L"], c["L"] / c["s"], c["s"]), fs=f_)
    EFR[key] = runset(ef, {})
    for k, v in EFR[key].items(): P(f"  eFEDS {key:10s} {k:28s} f* {v['fs']:.3f} L {v['L']:+.4f} +- {v['sL']:.4f} (Z {v['Z']:+.2f}) {v['word']}")
KA2["eFEDS2e14"] = abs(EFR["2e+14|0.35"]["base|primary|canonical|0.672"]["L"] - SBR["cag5"]["E1|2e+14|0.35"]["cells"]["primary|0.672"]["L"])
check("KA2", max(KA2.values()) <= 1e-4 and ka2c <= 1e-6, "base at measured stars vs sbc1_results.json, |d| " + ", ".join(f"{k} {v:.1e}" for k, v in KA2.items()) + f"; LoCuSS mode off vs record at f* 0.034 |d| {ka2c:.1e}")
mode("base")
# ---------------------------------------------------------------------------------------------- record grader (cache from glc3_record.py)
SJ = json.load(open(os.path.join(SB, "sbc1_stars.json"))); KD = SJ["kids"]; XM_ = SJ["xcop"]["med"]
CJ = os.path.join(HERE, "cache_jobs"); G9 = ["0.034", "0.0615", "0.10", "0.15", "0.20", "0.30", "0.45", "0.60", "0.80"]; G7 = G9[:7]; GM = ["0.10", "0.15", "0.30", "0.45"]
def load(dirp, name, grid): return {float(g): json.load(open(os.path.join(dirp, f"{name}_{g}.json"))) for g in grid}
RJ = {"R2M1": load(CJ, "R2M1", G9), "K2M1": load(CJ, "K2M1", G9), "R2MUT": load(CJ, "R2MUT", GM), "K2MUT": load(CJ, "K2MUT", GM),
      **{f"R2{v}": load(CJ, f"R2{v}", G7) for v in ("P24", "CL", "UP", "DN")}, "base": load(os.path.join(SB, "cache_jobs"), "BASE", G9),
      "K2rec": load(os.path.join(UP, "K2S1_k2_with_measured_stars", "cache_jobs"), "K2", G9)}
OFF = json.load(open(os.path.join(CJ, "OFF_0.034.json")))
HH = ("h0672", "h0686"); KEYS = list(RJ["base"][0.034]["cells"]["canonical"]["h0672"].keys())
dz = max(abs(OFF["cells"][f][h][k]["Z"] - RJ["base"][0.034]["cells"][f][h][k]["Z"]) for f in FEET for h in HH for k in KEYS)
dx = max(abs(OFF["xcop"][f]["mean"] - RJ["base"][0.034]["xcop"][f]["mean"]) for f in FEET)
check("KA3", dz <= 0.005 and dx <= 0.001 and abs(OFF["xcop"]["canonical"]["mean"] - 0.013) <= 0.001, f"record-grader mode off at f* 0.034 vs SBC1 BASE_0.034: max |dZ| {dz:.1e}, X-COP |d| {dx:.1e} (mean {OFF['xcop']['canonical']['mean']:+.4f})")
BASEPASS = [k for k in KEYS if all(abs(RJ["base"][float(x)]["cells"][f][h][k]["Z"]) <= 2 for x in ("0.034", "0.0615") for f in FEET for h in HH)]
sp0 = json.dumps(OFF["sparc"], sort_keys=True); g0 = {f: OFF["groups"][f]["Z"] for f in FEET}
spd = [f"{n}_{x}" for n, J in RJ.items() if n not in ("base", "K2rec") for x, Q in J.items() if json.dumps(Q["sparc"], sort_keys=True) != sp0]
gpd = [f"{n}_{x}" for n, J in RJ.items() if n not in ("base", "K2rec") for x, Q in J.items() if any(abs(Q["groups"][f]["Z"] - g0[f]) > 0 for f in FEET)]
check("KA5", not spd and not gpd, f"SPARC byte-identical and groups Z identical to mode off in every model job: SPARC diffs {spd or 'none'}, groups diffs {gpd or 'none'}")
def interp(J, fs, getter):
    XS = sorted(J); LX = np.log10(1 + np.array(XS)); v = np.array([getter(J[x]) for x in XS])
    return float(np.interp(math.log10(1 + fs), LX, v)), bool(fs < XS[0] - 1e-12 or fs > XS[-1] + 1e-12)
def kids_word(k, zs):
    if all(abs(z) <= 2 for z in zs): return "PASSES"
    if k in BASEPASS: return "BREAKS"
    if any(z > 2 for z in zs): return "STILL FAILS"
    return "FAILS LOW (overshoot)"
def record_read(J, fk, fx, ft3):
    o = dict(fk=fk, fx=fx, ft3=ft3, keys={}, words={}, xcop={}, groups={}, breaks=[], ext=False)
    for k in KEYS:
        zs = []
        for f in FEET:
            for h in HH:
                z, e = interp(J, fk, lambda Q: Q["cells"][f][h][k]["Z"]); o["keys"][f"{f}|{h}|{k}"] = z; o["ext"] |= e; zs.append(z)
        o["words"][k] = kids_word(k, zs)
        if o["words"][k] == "BREAKS": o["breaks"].append(k)
    zs = []
    for f in FEET:
        for h in HH:
            z, e = interp(J, ft3, lambda Q: Q["cells"][f][h]["G-OUT-M3"]["Z"]); o["keys"][f"{f}|{h}|G-OUT-M3@tercile"] = z; zs.append(z)
    o["words"]["G-OUT-M3@tercile"] = kids_word("G-OUT-M3", zs)
    xb = False
    for f in FEET:
        mx, e1 = interp(J, fx, lambda Q: Q["xcop"][f]["mean"]); rx, e2 = interp(J, fx, lambda Q: Q["xcop"][f]["rms"]); o["ext"] |= e1 or e2
        o["xcop"][f] = dict(mean=mx, rms=rx); xb |= abs(mx) > 0.05 or rx > 0.10
        gz, _ = interp(J, fk, lambda Q: Q["groups"][f]["Z"]); o["groups"][f] = gz
    o["words"]["X-COP"] = "BREAKS" if xb else "PASSES"; o["words"]["groups"] = "BREAKS" if any(abs(v) > 2 for v in o["groups"].values()) else "PASSES"
    o["words"]["SPARC"] = "BREAKS" if spd else "PASSES (byte-identical)"
    for k in ("X-COP", "groups", "SPARC"):
        if o["words"][k] == "BREAKS": o["breaks"].append(k)
    return o
fk0, fx0, ft0 = KD["A22c"]["med"], XM_["fs_primary"][0], KD["A22c"]["terc"][2]
STAR = {"primary": (fk0, fx0, ft0), "icl0": (KD["A22_icl0"]["med"], XM_["fs_A22_icl0"][0], KD["A22_icl0"]["terc"][2]),
        "icl40": (KD["A22_icl40"]["med"], XM_["fs_A22_icl40"][0], KD["A22_icl40"]["terc"][2]), "imf1.5": (fk0 * 1.5, fx0 * 1.5, ft0 * 1.5),
        "imf1.78": (fk0 * 10 ** 0.25, fx0 * 10 ** 0.25, ft0 * 10 ** 0.25), "K18": (KD["K18"]["med"], XM_["fs_K18rel"][0], KD["K18"]["terc"][2]),
        "0.034": (0.034, 0.034, 0.034), "0.0615": (0.0615, 0.0615, 0.0615)}
REC = {}
for m in ("base", "K2rec", "R2M1", "K2M1"):
    for s_, t_ in STAR.items(): REC[f"{m}|{s_}"] = record_read(RJ[m], *t_)
for m in ("R2MUT", "K2MUT", "R2P24", "R2CL", "R2UP", "R2DN"): REC[f"{m}|primary"] = record_read(RJ[m], *STAR["primary"])
P("\n== record grader (KiDS 15 keys + row 20 at the tercile f*, X-COP at its measured f*, groups, SPARC); base-passing KiDS keys: " + ", ".join(BASEPASS))
for k, o in REC.items():
    kk = o["keys"]
    P(f"  {k:18s} f*_KiDS {o['fk']:.3f} tercile {o['ft3']:.3f} f*_XCOP {o['fx']:.3f}{' [EXTRAPOLATED]' if o['ext'] else ''}")
    for f in FEET:
        P(f"     {f:9s} " + " | ".join(f"{h}: " + " ".join(f"{kx.replace('G-', '')} {kk[f'{f}|{h}|{kx}']:+.2f}" for kx in KEYS) + f" M3@terc {kk[f'{f}|{h}|G-OUT-M3@tercile']:+.2f}" for h in HH))
    P(f"     X-COP mean/rms {o['xcop']['canonical']['mean']:+.4f}/{o['xcop']['canonical']['rms']:.4f} (alt {o['xcop']['alt']['mean']:+.4f}/{o['xcop']['alt']['rms']:.4f}); groups {o['groups']['canonical']:+.2f}")
    P(f"     words: " + "; ".join(f"{kx} {w}" for kx, w in o["words"].items() if w != "PASSES") + f" | BREAKS {o['breaks'] if o['breaks'] else 'none'}")
# ---------------------------------------------------------------------------------------------- words
def cellset(D, m, R, keys=None):
    return {k: v for k, v in D.items() if k.startswith(f"{m}|{R}|") and (keys is None or k.split("|", 2)[2] in keys)}
def sample_word(D, base_word, m, R="primary", cells=None):
    ws = [v["word"] for v in cellset(D, m, R, cells).values()]
    if base_word == "PASSES":
        if any(w in ("STILL FAILS", "FAILS LOW") for w in ws): return "BREAKS"
        if any(w.startswith("NO VERDICT (over 2") for w in ws): return "NO VERDICT (STRAINS)"
        if all(w == "PASSES" for w in ws): return "PASSES"
        return "NO VERDICT (cells disagree)"
    return ws[0] if len(set(ws)) == 1 else "NO VERDICT (cells disagree): " + " / ".join(sorted(set(ws)))
BASEW = {"LoCuSS": C2S["S1"]["word"], "CCCP": C2S["S2"]["word"], "CLASH": C2S["S3"]["word"], "XXL": C2S["S4"]["word"],
         "SPT": json.load(open(os.path.join(UP, "CAG5_efeds_spt_lensing_amplitude", "cag5_results.json")))["S1"]["words"]["all"]["word"]}
P("   base words (record law, record stars): " + ", ".join(f"{k} {v}" for k, v in BASEW.items()))
def all_words(m, R="primary", cells=None):
    W = {}
    hc = cellset(H, m, R, cells)
    def hw(key, base_pass=False):
        ws = sorted({v[key] for v in hc.values()}); w = ws[0] if len(ws) == 1 else "NO VERDICT (cells disagree)"
        return ("BREAKS" if w != "PASSES" else w) if base_pass else w
    W["HSC L_out"] = hw("word"); W["HSC L_anc"] = hw("word_anc"); W["HSC shape A"] = hw("word_A", True)
    for sn in SETS2: W[NAME[sn]] = sample_word(S2R[sn], BASEW[NAME[sn]], m, R, cells)
    W["SPT"] = sample_word(S5R, BASEW["SPT"], m, R, cells)
    for key in EFR: W[f"eFEDS {key}"] = sample_word(EFR[key], "x", m, R, cells)
    for k, w in REC[f"{m}|{R}"]["words"].items(): W[k if k in ("X-COP", "groups", "SPARC") else f"KiDS {k}"] = w
    brk = sorted(k for k, w in W.items() if w == "BREAKS"); strn = sorted(k for k, w in W.items() if "STRAINS" in w)
    row20 = W["KiDS G-OUT-M3"] == "PASSES" and W["KiDS G-OUT-M3@tercile"] == "PASSES"
    closes = not brk and not strn and W["HSC L_out"] == "PASSES" and W["HSC L_anc"] == "PASSES" and row20
    # PARTLY (frozen section 4): against the record law at the same stars
    bm = "base" if m.startswith("R2") else "K2rec"
    dL = [abs(H[f"{bm}|{R}|{f}|{h}"]["L"] if f"{bm}|{R}|{f}|{h}" in H else np.nan) - abs(H[f"{m}|{R}|{f}|{h}"]["L"]) for f in FEET for h in HS] if R == "primary" else \
         [abs(H[f"{bm}|{R}|canonical|{h}"]["L"]) - abs(H[f"{m}|{R}|canonical|{h}"]["L"]) for h in HS if f"{bm}|{R}|canonical|{h}" in H]
    dZ = [abs(REC[f"{bm}|{R}"]["keys"][f"{f}|{h}|G-OUT-M3"]) - abs(REC[f"{m}|{R}"]["keys"][f"{f}|{h}|G-OUT-M3"]) for f in FEET for h in HH]
    bw = {k: w for k, w in all_words_base(bm, R).items()} if bm else {}
    newpass = sorted(k for k, w in W.items() if w == "PASSES" and bw.get(k, "PASSES") not in ("PASSES", "PASSES (byte-identical)"))
    partly = (len(dL) > 0 and all(d >= 0.03 for d in dL)) or all(d >= 1.0 for d in dZ) or bool(newpass)
    word = ("BREAKS " + ", ".join(brk)) if brk else ("CLOSES" if closes else ("PARTLY" if partly else "DOES NOT CLOSE"))
    return dict(words=W, breaks=brk, strains=strn, word=word, dL_toward0=dL, dZrow20_toward0=dZ, newly_passing=newpass)
def all_words_base(bm, R):
    W = {}
    if bm == "base":
        hc = {k: v for k, v in H.items() if k.startswith(f"base|{R}|")}
    else:
        hc = {k: v for k, v in H.items() if k.startswith(f"K2rec|{R}|")}
    if hc:
        ws = sorted({v["word"] for v in hc.values()}); W["HSC L_out"] = ws[0] if len(ws) == 1 else "NO VERDICT (cells disagree)"
        ws = sorted({v["word_anc"] for v in hc.values()}); W["HSC L_anc"] = ws[0] if len(ws) == 1 else "NO VERDICT (cells disagree)"
    for k, w in REC[f"{bm}|{R}"]["words"].items(): W[k if k in ("X-COP", "groups", "SPARC") else f"KiDS {k}"] = w
    if bm == "base":
        for sn in SETS2: W[NAME[sn]] = S2R[sn]["base|primary|canonical|0.672"]["word"]
        W["SPT"] = S5R["base|primary|canonical|0.672"]["word"]
        for key in EFR: W[f"eFEDS {key}"] = EFR[key]["base|primary|canonical|0.672"]["word"]
    return W
# MUTATE (frozen: HSC L_out, every cell, primary stars; required when the change is >= 0.002 dex)
MUT = {}
for m, mm, bm in (("R2M1", "R2MUT", "base"), ("K2M1", "K2MUT", "K2rec")):
    mt = []; bites = True; power = False
    for foot in FEET:
        for h in HS:
            b0 = H[f"{bm}|primary|{foot}|{h}"]["L"]; dc = H[f"{m}|primary|{foot}|{h}"]["L"] - b0; dm = H[f"{mm}|primary|{foot}|{h}"]["L"] - b0
            power |= abs(dc) >= 0.002; ok = np.sign(dm) == -np.sign(dc) and abs(dm) >= 0.5 * abs(dc); bites &= bool(ok); mt.append((f"{foot}|{h}", round(dc, 4), round(dm, 4)))
    rz = (REC[f"{m}|primary"]["keys"]["canonical|h0672|G-OUT-M3"] - REC[f"{bm}|primary"]["keys"]["canonical|h0672|G-OUT-M3"],
          REC[f"{mm}|primary"]["keys"]["canonical|h0672|G-OUT-M3"] - REC[f"{bm}|primary"]["keys"]["canonical|h0672|G-OUT-M3"])
    MUT[m] = dict(bites=bool(bites), power=bool(power), cells=mt, row20_dZ=rz)
    P(f"\nMUTATE {m} (gas change sign-flipped, primary stars), HSC L_out (cell, model dL, mutant dL vs {bm}): {mt} -> {'BITES' if bites else 'DOES NOT BITE'}{'' if power else ' (change < 0.002 dex: not required)'}; row 20 dZ model {rz[0]:+.2f}, mutant {rz[1]:+.2f}")
checks_ok = all(CHK.values())
OUT = {}
for m in ("R2M1", "K2M1"):
    ov = all_words(m, "primary"); mb = MUT[m]["bites"] or not MUT[m]["power"]
    word = ov["word"] if (checks_ok and mb) else "NO VERDICT" + ("" if checks_ok else " (a known-answer check failed)") + ("" if mb else " (MUTATE does not bite)")
    FR = {}
    for b in BRK4:
        ob = all_words(m, b, [f"canonical|{h}" for h in HS])
        if ob["word"] != ov["word"] or ob["breaks"] != ov["breaks"]: FR[f"stars {b}"] = ob["word"]
        P(f"   {m} star bracket {b:8s}: {ob['word']} | non-PASSES: " + "; ".join(f"{k} {w}" for k, w in ob["words"].items() if w != "PASSES"))
    ob = all_words(m, "K18", [f"canonical|{h}" for h in HS]); P(f"   {m} reported K18: {ob['word']}")
    if m == "R2M1":
        for v in ("P24", "CL", "UP", "DN"):
            ob = all_words(f"R2{v}", "primary")
            if ob["word"] != ov["word"] or ob["breaks"] != ov["breaks"]: FR[f"gas {v}"] = ob["word"]
            P(f"   R2 gas variant {v:4s}: {ob['word']} | dL toward 0 {[round(x, 3) for x in ob['dL_toward0']]} | row 20 dZ toward 0 {[round(x, 2) for x in ob['dZrow20_toward0']]} | non-PASSES: " + "; ".join(f"{k} {w}" for k, w in ob["words"].items() if w != "PASSES"))
    OUT[m] = dict(overall=ov, word=word, fragile=FR)
    P(f"\n== {m} KEY WORDS (primary stars): " + "; ".join(f"{k}: {w}" for k, w in ov["words"].items()))
    P(f"== {m} dL toward 0 (HSC L_out, 4 cells) {[round(x, 4) for x in ov['dL_toward0']]}; row 20 dZ toward 0 {[round(x, 2) for x in ov['dZrow20_toward0']]}; newly passing {ov['newly_passing']}")
    P(f"== {m} WORD: {word}" + (f" [STRAINS {', '.join(ov['strains'])}]" if ov["strains"] else "") + (" [FRAGILE: " + "; ".join(f"{k} -> {v}" for k, v in FR.items()) + "]" if FR else " [not FRAGILE]"))
P(f"\n== LANE WORD (R2 reading, M1, measured stars): {OUT['R2M1']['word']}" + (" [FRAGILE]" if OUT["R2M1"]["fragile"] else ""))
RES = dict(checks=CHK, KA2=KA2, H=H, cag2=S2R, spt=S5R, efeds=EFR, record=dict(REC=REC, basepass=BASEPASS, sparc_diff=spd, groups_diff=gpd),
           mutate=MUT, out=OUT, runtime_s=time.time() - T0)
json.dump(RES, open(os.path.join(HERE, "glc3_results.json"), "w"), indent=1, default=lambda x: float(x) if np.isscalar(x) else str(x))
open(os.path.join(HERE, "glc3.out"), "w").write("\n".join(LOG) + "\n")
P(f"runtime {time.time() - T0:.1f} s")

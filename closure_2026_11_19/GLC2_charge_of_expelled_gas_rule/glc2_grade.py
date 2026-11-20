#!/usr/bin/env python3
"""GLC2 grade (CANDIDATES_FROZEN.md): candidate G2 STAR-CLOSURE (NOT ADOPTED): cold = lambda x the record's cluster-path cold function,
lambda = max(1, s / s_c), s = f*/(1 + f*) of the cluster (SBC1 measured stars), s_c the X-COP median under the same stellar rule.
Reuses read only: GLC2's frozen rules (glc2_rules.py), SBC1's stellar rules (sbc1_stars.py) and K2S1's wiring of ESH1's grader (HSC),
CAG2's grader (LoCuSS / CCCP / CLASH / XXL), CAG5's grader (SPT x HST, eFEDS); the record grader via this lane's cache (glc2_record.py).
Nothing is written outside this folder.
    python3 -I glc2_grade.py      -> glc2_results.json, glc2.out
kappa = 1/2 and X FITTED; cold dark energy is a gravitating field component, never a particle; not theory closed."""
import os, sys, json, math, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE)
SB = os.path.join(UP, "SBC1_cluster_stellar_budget")
sys.path.insert(0, SB); import sbc1_stars as ST; sys.path.pop(0)
RULESRC = open(os.path.join(HERE, "glc2_rules.py")).read()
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
SJ = json.load(open(os.path.join(SB, "sbc1_stars.json"))); KD = SJ["kids"]; XM_ = SJ["xcop"]["med"]
F4 = lambda x: float(f"{x:.4f}")
SC = {"primary": F4(XM_["fs_primary"][0]), "icl0": F4(XM_["fs_A22_icl0"][0]), "icl40": F4(XM_["fs_A22_icl40"][0]),
      "imf1.5": F4(XM_["fs_primary"][0] * 1.5), "imf1.78": F4(XM_["fs_primary"][0] * 10 ** 0.25), "K18": F4(XM_["fs_K18rel"][0])}
def mstar_rel(M, z, R): return ST.mstar_a22(M, z, R["icl"], R["imf"]) if R["rule"] == "A22c" else ST.mstar_k18(M, R["imf"])
FEET = ("canonical", "alt"); HS = (0.672, 0.686)
P("GLC2 grade: G2 STAR-CLOSURE (NOT ADOPTED), lambda = max(1, s/s_c); kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed")
P("   s_c (X-COP f* per stellar rule): " + ", ".join(f"{k} {v}" for k, v in SC.items()))
# ---------------------------------------------------------------------------------------------- graders (read only) and the hook
E = ro_exec(os.path.join(UP, "ESH1_erass1_independent_shear_outer", "esh1_grade.py"), "RES = dict(tag=TAG", "esh1_ro")
D2 = ro_exec(os.path.join(UP, "CAG2_per_cluster_lensing_amplitude", "cag2_grade.py"), "RES = dict(tag=TAG, sets={}, checks={})", "cag2_ro")
C5P = os.path.join(UP, "CAG5_efeds_spt_lensing_amplitude", "cag5_grade.py")
D5 = ro_exec(C5P, "RES = dict(tag=TAG, checks=CHK)", "cag5_ro"); _t5 = open(C5P).read()
for a_, b_ in (("MPIV = ", 'P("\\n== E1 eFEDS'), ("def s1_eval", "S1R = {}")):   # definitions only (as SBC1 / K2S1)
    exec(compile(_t5[_t5.index(a_):_t5.index(b_)], "cag5_ro_defs", "exec"), D5)
GR = {"E": E, "D2": D2, "D5": D5}
NZS = {k: v["NZ"] for k, v in GR.items()}; NSS = {k: v["NS"] for k, v in GR.items()}; ORIG = {k: v["zn1_fn"] for k, v in NZS.items()}
HOOKW = {}
for nk in NZS:
    W = dict(NZS[nk]); W["zn1_fn"] = ORIG[nk]; W["CAG_CFG"] = {"mode": "off"}; exec(RULESRC, W); HOOKW[nk] = W
MODE = {"m": "base", "sc": None, "lamc": None}; LAMS = []
def set_mode(m, sc=None, lamc=None):
    MODE.update(m=m, sc=sc, lamc=lamc); E["_FB"].clear(); D2["_C"].clear()
    for nk, NZ in NZS.items():
        if m == "base": NZ["zn1_fn"] = ORIG[nk]; continue
        W = HOOKW[nk]
        def hooked(foot, tag, pp, z, W=W, o=ORIG[nk], nk=nk):
            f = o(foot, tag, pp, z); fs = float(NSS[nk]["FSTAR_INJ"])
            if MODE["m"] == "D1": return (lambda r, f=f, l=MODE["lamc"]: l * f(r))     # reported diagnostic, uniform lambda
            if MODE["m"] == "off": W["CAG_CFG"] = {"mode": "off"}
            else: W["CAG_CFG"] = {"mode": "LAM", "fs": fs, "sc": MODE["sc"], "mut": MODE["m"] == "G2MUT"}
            g = W["cag_apply"](f, foot, pp, z); st = W["CAG_STAT"]
            if st: LAMS.append((nk, fs, st[-1]["lam"])); st.clear()
            return g
        NZ["zn1_fn"] = hooked
# ---------------------------------------------------------------------------------------------- HSC
BINS = ("H_z1", "H_z2", "H_z3"); DATA = {s: E["dset"](s) for s in BINS + ("H_all63",)}; CLS = dict(E["ZB"]); CLS["H_all63"] = E["A63"]
def hz(fsfn, h, foot="canonical", gas="0", ha=False):
    gs = []
    for b in BINS:
        R, d, s = DATA[b]; gs.append(E["grade"](R, d, s, E["stack"](CLS[b], R, lambda c, r: E["model_formb"](c, r, fsfn(c), h, "B", foot=foot, gas=gas))))
    L = E["comb"](gs, "L"); A = E["comb"](gs, "A"); An = E["comb"]([dict(out=x["anc"]) for x in gs], "L"); w = lambda x: E["word"](x["v"], x["Z"], x["s"])
    o = dict(L=L["v"], sL=L["s"], Z=L["Z"], word=w(L), Lanc=An["v"], sLanc=An["s"], Zanc=An["Z"], word_anc=w(An), A=A["v"], sA=A["s"], ZA=A["Z"], word_A=w(A))
    if ha:
        R, d, s = DATA["H_all63"]; g = E["grade"](R, d, s, E["stack"](CLS["H_all63"], R, lambda c, r: E["model_formb"](c, r, fsfn(c), h, "B", foot=foot, gas=gas)))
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
set_mode("base")
H["base|0.034|canonical|0.672"] = hz(FSC(0.034), 0.672)
for h in HS: H[f"base|primary|canonical|{h}"] = hz(fs_H(RULES["primary"]), h)
set_mode("off"); H["off|0.034|canonical|0.672"] = hz(FSC(0.034), 0.672)
set_mode("G2", sc=0.0615); H["G2|record0.034_sc0.0615|canonical|0.672"] = hz(FSC(0.034), 0.672)
set_mode("G2", sc=SC["primary"]); LAMS.clear()
for foot in FEET:
    for h in HS: H[f"G2|primary|{foot}|{h}"] = hz(fs_H(RULES["primary"]), h, foot, ha=True)
LH = [l for nk, fs, l in LAMS if nk == "E"]; P(f"   lambda on the HSC clusters (primary): median {np.median(LH):.3f}, 16-84 {np.percentile(LH, 16):.3f}-{np.percentile(LH, 84):.3f}, n calls {len(LH)}")
for g in ("+", "-"): H[f"G2|primary|canonical|0.672|gas{g}"] = hz(fs_H(RULES["primary"], 0.005 + E["GASD"][g]), 0.672, gas=g)
for b in BRK4 + ("K18",):
    set_mode("G2", sc=SC[b])
    for h in HS: H[f"G2|{b}|canonical|{h}"] = hz(fs_H(RULES[b]), h)
set_mode("G2MUT", sc=SC["primary"])
for foot in FEET:
    for h in HS: H[f"G2MUT|primary|{foot}|{h}"] = hz(fs_H(RULES["primary"]), h, foot)
D1 = {}
for lc in (1.0, 1.25, 1.5, 1.75, 2.0, 2.5):
    set_mode("D1", lamc=lc); D1[f"HSC|{lc}"] = hz(fs_H(RULES["primary"]), 0.672)
for k, v in H.items():
    P(f"  {k:40s} L_out {v['L']:+.4f} +- {v['sL']:.4f} (Z {v['Z']:+.2f}) {v['word']:24s} L_anc {v['Lanc']:+.4f} (Z {v['Zanc']:+.2f}) {v['word_anc']:24s} A {v['A']:+.3f} (Z {v['ZA']:+.2f}) {v['word_A']}"
      + (f" | H-A L_out {v['HA_L']:+.3f} (Z {v['HA_Z']:+.2f}) {v['HA_word']}" if "HA_L" in v else ""))
P("  D1 (reported diagnostic, uniform lambda, primary stars, canonical h 0.672): " + "; ".join(f"lambda {k.split('|')[1]} L_out {v['L']:+.3f} L_anc {v['Lanc']:+.3f}" for k, v in D1.items()))
SBR = json.load(open(os.path.join(SB, "sbc1_results.json")))
ESR = json.load(open(os.path.join(UP, "ESH1_erass1_independent_shear_outer", "esh1_results.json")))["HZ_combined"]["formB"]
ka1 = abs(H["off|0.034|canonical|0.672"]["L"] - ESR["canonical|0.034|0.672"]["L"]["v"]) + abs(H["base|0.034|canonical|0.672"]["L"] - ESR["canonical|0.034|0.672"]["L"]["v"])
check("KA1", ka1 <= 1e-6, f"hook off and base at f* 0.034 vs ESH1 +{ESR['canonical|0.034|0.672']['L']['v']:.4f}: |d| {ka1:.1e}")
ka4 = abs(H["G2|record0.034_sc0.0615|canonical|0.672"]["L"] - H["base|0.034|canonical|0.672"]["L"]) + abs(H["G2|record0.034_sc0.0615|canonical|0.672"]["A"] - H["base|0.034|canonical|0.672"]["A"])
check("KA4", ka4 <= 1e-6, f"G2 at the record's stars (f* 0.034, s_c from 0.0615) = base: |d| {ka4:.1e}")
KA2 = {"H": abs(H["base|primary|canonical|0.672"]["L"] - SBR["H"]["cells"]["primary|canonical|0.672"]["L"])}
# ---------------------------------------------------------------------------------------------- CAG2 samples
ORIG_FS = D2["fstar_of"]; CUR = {"R": RULES["primary"]}
def fs_c2(sname, c, mode, fs):
    if mode != "sbc": return ORIG_FS(sname, c, mode, fs)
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
    set_mode("base"); o["base|primary|canonical|0.672"] = st2(sn, 0.672)
    set_mode("G2", sc=SC["primary"]); LAMS.clear()
    for foot in FEET:
        for h in HS: o[f"G2|primary|{foot}|{h}"] = st2(sn, h, foot)
    LS = [l for nk, fs, l in LAMS if nk == "D2"]; o["lambda_median"] = float(np.median(LS)) if LS else None
    for b in BRK4 + ("K18",):
        set_mode("G2", sc=SC[b])
        for h in HS: o[f"G2|{b}|canonical|{h}"] = st2(sn, h, R=b)
    if sn in ("S1", "S2"):
        set_mode("G2MUT", sc=SC["primary"]); o["G2MUT|primary|canonical|0.672"] = st2(sn, 0.672)
        for lc in (1.0, 1.25, 1.5):
            set_mode("D1", lamc=lc); D1[f"{NAME[sn]}|{lc}"] = st2(sn, 0.672)
    S2R[sn] = o
    P(f"  {NAME[sn]}: lambda median (primary) {o['lambda_median']}")
    for k, v in o.items():
        if isinstance(v, dict): P(f"  {NAME[sn]:6s} {k:32s} L_S {v['L']:+.4f} +- {v['sL']:.4f} (Z {v['Z']:+.2f}) {v['word']}")
    KA2[NAME[sn]] = abs(o["base|primary|canonical|0.672"]["L"] - SBR["cag2"][sn]["cells"]["canonical|0.672"]["L"])
P("  D1 samples (uniform lambda): " + "; ".join(f"{k} L_S {v['L']:+.3f}" for k, v in D1.items() if not k.startswith("HSC")))
# ---------------------------------------------------------------------------------------------- CAG5: SPT x HST and eFEDS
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
def spt(h, foot="canonical", R="primary"):
    r = D5["sample"](S5, [D5["s1_eval"](c, fs_spt(c, RULES[R]), h, foot) for c in S5], "B")
    return dict(L=r["L"], sL=r["s"], Z=r["Z"], word=r["word"])
P("\n== CAG5 SPT x HST (13)")
o = {}
set_mode("base"); o["base|primary|canonical|0.672"] = spt(0.672)
set_mode("G2", sc=SC["primary"]); LAMS.clear()
for foot in FEET:
    for h in HS: o[f"G2|primary|{foot}|{h}"] = spt(h, foot)
o["lambda_median"] = float(np.median([l for nk, fs, l in LAMS if nk == "D5"]))
for b in BRK4 + ("K18",):
    set_mode("G2", sc=SC[b])
    for h in HS: o[f"G2|{b}|canonical|{h}"] = spt(h, R=b)
P(f"  SPT lambda median {o['lambda_median']:.3f}")
for k, v in o.items():
    if isinstance(v, dict): P(f"  SPT    {k:32s} L_S {v['L']:+.4f} +- {v['sL']:.4f} (Z {v['Z']:+.2f}) {v['word']}")
KA2["SPT"] = abs(o["base|primary|canonical|0.672"]["L"] - SBR["cag5"]["SPT"]["cells"]["canonical|0.672"]["L"]); S5R = o
P("\n== CAG5 eFEDS relation level (A22c stars at the pivot)")
G0 = D5["G0"]; EFR = {}
for M, z in ((2e14, 0.35), (5e13, 0.35)):
    key = f"{M:.0e}|{z}"; mg0 = D5["Mg_rel"](M, z, G0["Ag"], G0["Bg"], G0["gg"], G0["dg"]); o = {}
    def ef(h, foot="canonical", R="primary"):
        f_ = mstar_rel(M, z, RULES[R]) / mg0; c = D5["e1_cell"](M, z, f_, h, foot)["B"]
        return dict(L=c["L"], sL=c["s"], Z=c["L"] / c["s"], word=D5["word"](c["L"], c["L"] / c["s"], c["s"]), fs=f_)
    set_mode("base"); o["base|primary|canonical|0.672"] = ef(0.672)
    set_mode("G2", sc=SC["primary"])
    for foot in FEET:
        for h in HS: o[f"G2|primary|{foot}|{h}"] = ef(h, foot)
    for b in BRK4 + ("K18",):
        set_mode("G2", sc=SC[b])
        for h in HS: o[f"G2|{b}|canonical|{h}"] = ef(h, R=b)
    for k, v in o.items():
        lam = max(1.0, (v["fs"] / (1 + v["fs"])) / (SC[k.split("|")[1]] / (1 + SC[k.split("|")[1]]))) if k.startswith("G2") else 1.0
        P(f"  eFEDS {key:10s} {k:28s} f* {v['fs']:.3f} lambda {lam:.3f} L {v['L']:+.4f} +- {v['sL']:.4f} (Z {v['Z']:+.2f}) {v['word']}")
    EFR[key] = o
KA2["eFEDS2e14"] = abs(EFR["2e+14|0.35"]["base|primary|canonical|0.672"]["L"] - SBR["cag5"]["E1|2e+14|0.35"]["cells"]["primary|0.672"]["L"])
check("KA2", max(KA2.values()) <= 1e-4, "base at measured stars vs sbc1_results.json, |d| " + ", ".join(f"{k} {v:.1e}" for k, v in KA2.items()))
set_mode("base")
# ---------------------------------------------------------------------------------------------- record grader (cache from glc2_record.py)
JB = json.load(open(os.path.join(HERE, "glc2_jobs.json"))); BR = JB["BR"]; CJ = os.path.join(HERE, "cache_jobs")
def jl(name, fs): return json.load(open(os.path.join(CJ, f"{name}_{fs:.4f}.json" if not isinstance(fs, str) else f"{name}_{fs}.json")))
SBJ = {x: json.load(open(os.path.join(SB, "cache_jobs", f"BASE_{x}.json"))) for x in ("0.034", "0.0615", "0.30")}
HH = ("h0672", "h0686"); KEYS = list(SBJ["0.034"]["cells"]["canonical"]["h0672"].keys())
OFF = jl("OFF", "0.30")
dz = max(abs(OFF["cells"][f][h][k]["Z"] - SBJ["0.30"]["cells"][f][h][k]["Z"]) for f in FEET for h in HH for k in KEYS)
dx = max(abs(OFF["xcop"][f]["mean"] - SBJ["0.30"]["xcop"][f]["mean"]) for f in FEET)
check("KA3", dz <= 0.005 and dx <= 0.001, f"record grader, hook off at f* 0.30 vs SBC1's BASE_0.30: max |dZ| {dz:.1e}, X-COP mean |d| {dx:.1e}; record base G-OUT-M3 at 0.034 "
      + f"{SBJ['0.034']['cells']['canonical']['h0672']['G-OUT-M3']['Z']:+.2f}/{SBJ['0.034']['cells']['canonical']['h0686']['G-OUT-M3']['Z']:+.2f}, X-COP {SBJ['0.034']['xcop']['canonical']['mean']:+.4f}")
BASEPASS = [k for k in KEYS if all(abs(SBJ[x]["cells"][f][h][k]["Z"]) <= 2 for x in ("0.034", "0.0615") for f in FEET for h in HH)]
sp0 = json.dumps(SBJ["0.034"]["sparc"], sort_keys=True); spd = []
for fn in sorted(os.listdir(CJ)):
    if fn.endswith(".json") and json.dumps(json.load(open(os.path.join(CJ, fn)))["sparc"], sort_keys=True) != sp0: spd.append(fn)
P(f"\n== record grader: base-passing KiDS keys {BASEPASS}; SPARC differs from SBC1's BASE_0.034 in: {spd if spd else 'none (byte-identical, all ' + str(len(os.listdir(CJ))) + ' jobs)'}")
def kids_word(k, zs):
    if all(abs(z) <= 2 for z in zs): return "PASSES"
    if k in BASEPASS: return "BREAKS"
    if any(z > 2 for z in zs): return "STILL FAILS"
    return "FAILS LOW (overshoot)"
def record_read(name, fk, ft3, fx):
    Jk, Jt, Jx = jl(name, fk), jl(name, ft3), jl(name, fx)
    o = dict(fk=fk, fx=fx, ft3=ft3, keys={}, words={}, xcop={}, groups={}, breaks=[], lam=(Jk["shp20"][0]["lam"] if Jk["shp20"] else None))
    for k in KEYS:
        zs = []
        for f in FEET:
            for h in HH: z = Jk["cells"][f][h][k]["Z"]; o["keys"][f"{f}|{h}|{k}"] = z; zs.append(z)
        o["words"][k] = kids_word(k, zs)
        if o["words"][k] == "BREAKS": o["breaks"].append(k)
    zs = []
    for f in FEET:
        for h in HH: z = Jt["cells"][f][h]["G-OUT-M3"]["Z"]; o["keys"][f"{f}|{h}|G-OUT-M3@tercile"] = z; zs.append(z)
    o["words"]["G-OUT-M3@tercile"] = kids_word("G-OUT-M3", zs)
    xb = False
    for f in FEET:
        o["xcop"][f] = dict(mean=Jx["xcop"][f]["mean"], rms=Jx["xcop"][f]["rms"]); xb |= abs(o["xcop"][f]["mean"]) > 0.05 or o["xcop"][f]["rms"] > 0.10
        o["groups"][f] = Jk["groups"][f]["Z"]
    o["words"]["X-COP"] = "BREAKS" if xb else "PASSES"; o["words"]["groups"] = "BREAKS" if any(abs(v) > 2 for v in o["groups"].values()) else "PASSES"
    o["words"]["SPARC"] = "BREAKS" if spd else "PASSES (byte-identical)"
    for k in ("X-COP", "groups", "SPARC"):
        if o["words"][k] == "BREAKS": o["breaks"].append(k)
    return o
REC = {b: record_read(f"G2-{b}", *BR[b]) for b in BR}
JM = jl("G2MUT-primary", BR["primary"][0]); JP = jl("G2-primary", BR["primary"][0])
for k, o in REC.items():
    kk = o["keys"]
    P(f"  {k:9s} f*_KiDS {o['fk']:.4f} (lambda {o['lam']:.3f}) tercile {o['ft3']:.4f} f*_XCOP {o['fx']:.4f}")
    for f in FEET:
        P(f"     {f:9s} " + " | ".join(f"{h}: " + " ".join(f"{kx.replace('G-', '')} {kk[f'{f}|{h}|{kx}']:+.2f}" for kx in KEYS) + f" M3@terc {kk[f'{f}|{h}|G-OUT-M3@tercile']:+.2f}" for h in HH))
    P(f"     X-COP mean/rms {o['xcop']['canonical']['mean']:+.4f}/{o['xcop']['canonical']['rms']:.4f} (alt {o['xcop']['alt']['mean']:+.4f}/{o['xcop']['alt']['rms']:.4f}); groups {o['groups']['canonical']:+.2f}")
    P(f"     words: " + "; ".join(f"{kx} {w}" for kx, w in o["words"].items() if w != "PASSES") + f" | BREAKS {o['breaks'] if o['breaks'] else 'none'}")
P(f"  MUTANT at f* {BR['primary'][0]:.4f}: G-OUT-M3 can h0672 {JM['cells']['canonical']['h0672']['G-OUT-M3']['Z']:+.2f}, G-OUT-all {JM['cells']['canonical']['h0672']['G-OUT-all']['Z']:+.2f} (G2 {JP['cells']['canonical']['h0672']['G-OUT-M3']['Z']:+.2f} / {JP['cells']['canonical']['h0672']['G-OUT-all']['Z']:+.2f})")
# ---------------------------------------------------------------------------------------------- words (K2S1's definitions)
def cellset(D, mode, R, keys=None):
    return {k: v for k, v in D.items() if isinstance(v, dict) and k.startswith(f"{mode}|{R}|") and "gas" not in k and (keys is None or k.split("|", 2)[2] in keys)}
def sample_word(D, base_word, R="primary", cells=None):
    ws = [v["word"] for v in cellset(D, "G2", R, cells).values()]
    if base_word == "PASSES":
        if any(w in ("STILL FAILS", "FAILS LOW") for w in ws): return "BREAKS"
        if any(w.startswith("NO VERDICT (over 2") for w in ws): return "NO VERDICT (STRAINS)"
        if all(w == "PASSES" for w in ws): return "PASSES"
        return "NO VERDICT (cells disagree)"
    return ws[0] if len(set(ws)) == 1 else "NO VERDICT (cells disagree): " + " / ".join(sorted(set(ws)))
BASEW = {"LoCuSS": C2S["S1"]["word"], "CCCP": C2S["S2"]["word"], "CLASH": C2S["S3"]["word"], "XXL": C2S["S4"]["word"],
         "SPT": json.load(open(os.path.join(UP, "CAG5_efeds_spt_lensing_amplitude", "cag5_results.json")))["S1"]["words"]["all"]["word"]}
P("   base words: " + ", ".join(f"{k} {v}" for k, v in BASEW.items()))
def all_words(R, cells=None):
    W = {}
    hc = cellset(H, "G2", R, cells)
    def hw(key, base_pass=False):
        ws = sorted({v[key] for v in hc.values()})
        w = ws[0] if len(ws) == 1 else "NO VERDICT (cells disagree)"
        return ("BREAKS" if w != "PASSES" else w) if base_pass else w
    W["HSC L_out"] = hw("word"); W["HSC L_anc"] = hw("word_anc"); W["HSC shape A"] = hw("word_A", True)
    for sn in SETS2: W[NAME[sn]] = sample_word(S2R[sn], BASEW[NAME[sn]], R, cells)
    W["SPT"] = sample_word(S5R, BASEW["SPT"], R, cells)
    for key in EFR: W[f"eFEDS {key}"] = sample_word(EFR[key], "x", R, cells)
    for k, w in REC[R]["words"].items(): W[k if k in ("X-COP", "groups", "SPARC") else f"KiDS {k}"] = w
    brk = sorted(k for k, w in W.items() if w == "BREAKS"); strn = sorted(k for k, w in W.items() if "STRAINS" in w)
    row20 = W["KiDS G-OUT-M3"] == "PASSES" and W["KiDS G-OUT-M3@tercile"] == "PASSES"
    closes = not brk and not strn and W["HSC L_out"] == "PASSES" and W["HSC L_anc"] == "PASSES" and row20
    word = ("BREAKS " + ", ".join(brk)) if brk else ("CLOSES ROW 20 AND THE GAP" if closes else "PARTLY")
    return dict(words=W, breaks=brk, strains=strn, word=word)
OV = all_words("primary", None)
mt = []; bites = True
for foot in FEET:
    for h in HS:
        b0 = H[f"base|primary|canonical|{h}"]["L"]; dc = H[f"G2|primary|{foot}|{h}"]["L"] - b0; dm = H[f"G2MUT|primary|{foot}|{h}"]["L"] - b0
        ok = np.sign(dm) == -np.sign(dc) and abs(dm) >= 0.5 * abs(dc); bites &= bool(ok); mt.append((f"{foot}|{h}", round(dc, 4), round(dm, 4)))
lc = S2R["S1"]["G2|primary|canonical|0.672"]["L"] - S2R["S1"]["base|primary|canonical|0.672"]["L"]; lm = S2R["S1"]["G2MUT|primary|canonical|0.672"]["L"] - S2R["S1"]["base|primary|canonical|0.672"]["L"]
P(f"\nMUTATE (G2's change sign-flipped, primary stars), HSC L_out (cell, G2 dL, mutant dL vs base at measured stars): {mt} -> {'BITES' if bites else 'DOES NOT BITE'}")
P(f"   reported: LoCuSS L_S G2 {lc:+.4f}, mutant {lm:+.4f}")
checks_ok = all(CHK.values())
WORD = OV["word"] if (checks_ok and bites) else "NO VERDICT" + ("" if checks_ok else " (a known-answer check failed)") + ("" if bites else " (MUTATE does not bite)")
FR = {}
for b in BRK4:
    ob = all_words(b, [f"canonical|{h}" for h in HS])
    if ob["word"] != OV["word"] or ob["breaks"] != OV["breaks"]: FR[b] = ob["word"]
    P(f"   bracket {b:8s}: {ob['word']}" + (f" [STRAINS {', '.join(ob['strains'])}]" if ob["strains"] else "") + " | non-PASSES: " + "; ".join(f"{k} {w}" for k, w in ob["words"].items() if w != "PASSES"))
ob = all_words("K18", [f"canonical|{h}" for h in HS]); P(f"   reported K18: {ob['word']} | non-PASSES: " + "; ".join(f"{k} {w}" for k, w in ob["words"].items() if w != "PASSES"))
P("\n== KEY WORDS (primary stars): " + "; ".join(f"{k}: {w}" for k, w in OV["words"].items()))
P(f"== G2 WORD: {WORD}" + (f" [STRAINS {', '.join(OV['strains'])}]" if OV["strains"] else "") + (f" [FRAGILE: " + "; ".join(f"{k} -> {v}" for k, v in FR.items()) + "]" if FR else " [not FRAGILE]"))
P("== G1 FELLIN-MASS: NOT PREDICTIVE (definition); G3 ENERGY: NOT PREDICTIVE (needs a new constant); G4 CHEMISTRY: NO VERDICT (no data on disk)")
RES = dict(checks=CHK, KA2=KA2, SC=SC, H=H, D1=D1, cag2=S2R, spt=S5R, efeds=EFR, record=dict(REC=REC, basepass=BASEPASS, sparc_diff=spd),
           mutate=dict(bites=bites, cells=mt, LoCuSS=(lc, lm)), overall=OV, word=WORD, fragile=FR, runtime_s=time.time() - T0)
json.dump(RES, open(os.path.join(HERE, "glc2_results.json"), "w"), indent=1, default=lambda x: float(x) if np.isscalar(x) else str(x))
open(os.path.join(HERE, "glc2.out"), "w").write("\n".join(LOG) + "\n")
P(f"runtime {time.time() - T0:.1f} s")

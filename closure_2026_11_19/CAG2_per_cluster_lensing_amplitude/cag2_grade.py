#!/usr/bin/env python3
"""CAG2 grade (FROZEN_CRITERIA.md + AMENDMENTS.md): per-cluster lensing mass vs form B (record's predictor via OCS1's ocs1_formb.py,
read only), Newton on baryons, and LCDM's same-rules baryon-fraction test, on LoCuSS, CCCP (sphere and projected), CLASH and XXL.
    python3 -I cag2_grade.py              # central run, brackets, trends, checks   -> cag2_results.json, cag2.out
    python3 -I cag2_grade.py --mutate     # MUTATE: gas masses (with gas radii) shuffled within S1 and S2 (seed 7)  -> *_MUTATE.*
kappa = 1/2 and X FITTED; cold dark energy is a gravitating field component, never a particle; not theory closed."""
import os, sys, json, math, importlib.util
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE)
OCS = os.path.join(UP, "OCS1_independent_outer_cluster_shear"); ESH = os.path.join(UP, "ESH1_erass1_independent_shear_outer")
spec = importlib.util.spec_from_file_location("ocs1_formb", os.path.join(OCS, "ocs1_formb.py")); F = importlib.util.module_from_spec(spec); spec.loader.exec_module(F)
MUT = "--mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""
LOG = []; CHK = {}
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def check(n, ok, t): CHK[n] = bool(ok); P(f"{n} {'PASS' if ok else 'FAIL'}: {t}")
NS, NZ, RM, RG, MSUN, KG = F.NS, F.NZ, F.RM, F.RG, F.MSUN, F.KG_PC2
G = 6.674e-11; MPC = 3.0857e22; PC = 3.0857e16; LN10 = math.log(10)
FB_COSMIC = 0.157
# ---------------- reference cosmologies of the papers (flat): rho_crit(z) in M_sun / Mpc^3
def rho_c(z, Om=0.3, h=0.7):
    H = 100e3 * h / MPC * math.sqrt(Om * (1 + z) ** 3 + 1 - Om); return 3 * H ** 2 / (8 * math.pi * G) * MPC ** 3 / MSUN
def r_delta(M14, z, D, Om=0.3): return (3 * M14 * 1e14 / (4 * math.pi * D * rho_c(z, Om))) ** (1 / 3)
def nfw_M(r, M200, c, z, Om):
    r200 = r_delta(M200, z, 200, Om); rs = r200 / c; m = lambda x: math.log(1 + x) - x / (1 + x)
    return M200 * m(r / rs) / m(c)
# ---------------- the record's gas shape (same lines as GC2_EXT_CODE) to move a gas mass from R_g to R500
def shape_ratio(Rg, R500):
    r = RG; rc = 0.15 * R500; sh = (1 + (r / rc) ** 2) ** (-1.0); sm = (1 + (R500 / rc) ** 2) ** (-1.0)
    sh = np.where(r > R500, sm * (r / R500) ** -NS["GC2_SLOPE"], sh)
    dm = 4 * np.pi * r ** 2 * sh; M = np.r_[0, np.cumsum(0.5 * (dm[1:] + dm[:-1]) * np.diff(r))]
    return float(np.interp(R500, r, M) / np.interp(Rg, r, M))
# ---------------- form B (ESH1's formb_full body) returning masses
_C = {}
def formb(Mg_in14, Rg, R500, z, fs, h, foot="canonical", gas=0.0):
    """Mg_in14 [1e14 M_sun, h70 paper frame] within Rg [Mpc, paper frame]; returns q and arrays in the TRUE (record) frame."""
    k = (round(Mg_in14, 6), round(Rg, 5), round(R500, 5), round(z, 4), fs, h, foot, gas)
    if k in _C: return _C[k]
    q = F.qd(z, h); Mg500 = Mg_in14 * (shape_ratio(Rg, R500) if abs(Rg - R500) > 1e-6 else 1.0) * 1e14 * q ** 2.5 * 10 ** gas
    NS["FSTAR_INJ"] = fs
    Mb, Mbt = NS["_gc2_ext"](Mg500, R500 * q, z, Mg500 * MSUN * (1 + fs) * 3.0)
    rta = NS["r_ta_com"](Mbt) / (1 + z); pp = dict(Mb=Mb, rta=rta, Mfair=NS["NAT_RRAT"] * Mbt, R500=R500 * q)
    f = NZ["zn1_fn"](foot, "A_c2b_refit", pp, z); Mt = Mb + f(RM)
    out = dict(q=q, Mb=Mb / MSUN, Mt=Mt / MSUN, rta=rta / MPC)
    for lab, M in (("B", Mt), ("N", Mb)):
        rho = np.gradient(M, RM) / (4 * np.pi * RM ** 2); Sig = NS["project_floor"](rho); ds = NS["dsig_from_sig"](Sig)
        out["S" + lab] = Sig / KG; out["D" + lab] = ds / KG   # M_sun / pc^2 on NS["RF"]
    _C[k] = out; return out
def m3d(o, lab, r_obs):   # paper-frame sphere mass [1e14] at paper-frame radius
    q = o["q"]; M = o["Mt"] if lab == "B" else o["Mb"]
    return float(np.exp(np.interp(math.log(q * r_obs), np.log(RG), np.log(np.maximum(M, 1e-30))))) / q / 1e14
def m2d(o, lab, R_obs):   # paper-frame cylinder mass [1e14]
    q = o["q"]; RF = NS["RF"]; Rt = q * R_obs
    sb = float(np.exp(np.interp(math.log(Rt), np.log(RF), np.log(o["S" + lab] + o["D" + lab]))))
    return math.pi * (Rt * 1e6) ** 2 * sb / q / 1e14
# ---------------- data
DS = json.load(open(os.path.join(HERE, "cag2_samples.json")))
S1, S2, S2p, S3, S4 = DS["S1"], DS["S2"], DS["S2p"], [c for c in DS["S3"] if not c["dropped"]], DS["S4"]
for c in S1: c["r500"] = r_delta(c["M_lens"], c["z"], 500, 0.3)
for c in S3:
    c["M_lens"] = nfw_M(c["r2500X"], c["M200c"], c["c200c"], c["z"], 0.27); c["e_lens"] = c["M_lens"] * c["e_M200c"] / c["M200c"]
    c["M_lens500"] = nfw_M(c["r500X"], c["M200c"], c["c200c"], c["z"], 0.27)
for c in S4:
    c["M_lens"] = nfw_M(c["r500MT"], c["M200c"], c["c200c"], c["z"], 0.28); c["e_lens"] = c["M_lens"] * c["e_M200c"] / c["M200c"]
    c["M500MT"] = 500 * rho_c(c["z"], 0.28) * 4 / 3 * math.pi * c["r500MT"] ** 3 / 1e14
if MUT:
    rng = np.random.default_rng(7)
    for S in (S1, S2):
        p = rng.permutation(len(S)); g = [(S[i]["Mgas"], S[i]["e_gas"], S[i]["r500"]) for i in p]
        for c, (a, b, r5) in zip(S, g): c["Mgas"], c["e_gas"], c["gas_r"] = a, b, r5
# per-sample: gas radius R_g, record R500 for the shape, aperture, lensing mass, kind
def spec_of(sname, c):
    if sname in ("S1", "S2"): rg = c.get("gas_r", c["r500"]); return dict(Mg=c["Mgas"], Rg=rg, R500=rg, ap=c["r500"], kind="3d", ML=c["M_lens"], eL=c["e_lens"])
    if sname == "S3": return dict(Mg=c["Mgas2500"], Rg=c["r2500X"], R500=c["r500X"], ap=c["r2500X"], kind="3d", ML=c["M_lens"], eL=c["e_lens"])
    if sname == "S3_r500": return dict(Mg=c["Mgas2500"], Rg=c["r2500X"], R500=c["r500X"], ap=c["r500X"], kind="3d", ML=c["M_lens500"], eL=c["M_lens500"] * c["e_M200c"] / c["M200c"])
    if sname == "S4": return dict(Mg=c["Mgas"], Rg=c["r500MT"], R500=c["r500MT"], ap=c["r500MT"], kind="3d", ML=c["M_lens"], eL=c["e_lens"])
    if sname == "S2p05": return dict(Mg=c["Mgas"], Rg=c["r500"], R500=c["r500"], ap=0.5, kind="2d", ML=c["Mp05"], eL=c["e_p05"])
    if sname == "S2p10": return dict(Mg=c["Mgas"], Rg=c["r500"], R500=c["r500"], ap=1.0, kind="2d", ML=c["Mp10"], eL=c["e_p10"])
    if sname == "S2_common": return spec_of("S2", c)
SETS = {"S1": S1, "S2": S2, "S3": S3, "S4": S4, "S2p05": S2p, "S2p10": S2p, "S3_r500": S3}
YB = {"S3": 0.85}   # r2500 aperture; all others r500 (cylinders: 0.90 as frozen for r500-scale baryons)
def fstar_of(sname, c, mode, fs):
    if mode != "stars": return fs
    if sname == "S1":
        if c.get("LK") is None: return None
        return 0.008 * c["LK"] / c["Mgas"]
    if sname == "S4": return 0.01 * c["M500MT"] / c["Mgas"]
    return 0.12
def predict(sname, c, model, fs, h, foot="canonical", gas=0.0, yb=None):
    sp = spec_of(sname, c); o = formb(sp["Mg"], sp["Rg"], sp["R500"], c["z"], fs, h, foot, gas)
    lab = "B" if model == "B" else "N"
    M = m3d(o, lab, sp["ap"]) if sp["kind"] == "3d" else m2d(o, lab, sp["ap"])
    if model == "L": M = M / ((yb if yb else YB.get(sname, 0.90)) * FB_COSMIC)
    return M
def sample_stat(sname, cls, model, fs, h, foot="canonical", gas=0.0, mode="chain", yb=None, nb=2000, seed=11):
    ML, MP, sg = [], [], []
    for c in cls:
        f_ = fstar_of(sname, c, mode, fs)
        if f_ is None: f_ = float(np.median([fstar_of(sname, x, mode, fs) for x in cls if fstar_of(sname, x, mode, fs) is not None]))
        sp = spec_of(sname, c); mp = predict(sname, c, model, f_, h, foot, gas, yb)
        ML.append(sp["ML"]); MP.append(mp); sg.append(math.hypot(sp["eL"] / max(sp["ML"], 1e-9), (c.get("e_gas") or 0) / sp["Mg"]) / LN10)
    ML, MP, sg = np.array(ML), np.array(MP), np.array(sg); L = math.log10(ML.sum() / MP.sum())
    rng = np.random.default_rng(seed); idx = rng.integers(0, len(ML), (nb, len(ML)))
    bs = np.log10(ML[idx].sum(1) / MP[idx].sum(1)); sL = float(np.std(bs))
    ok = ML > 0; Li = np.where(ok, np.log10(np.where(ok, ML, 1) / MP), np.nan)
    good = ok & (sg < 0.5); w = 1 / sg[good] ** 2
    return dict(L=L, sL=sL, Z=L / sL, n=len(ML), med=float(np.nanmedian(Li)), ivw=float((w * Li[good]).sum() / w.sum()) if good.any() else None,
                rms=float(np.nanstd(Li[good])) if good.sum() > 2 else None, Li=[None if not np.isfinite(x) else float(x) for x in Li], sig=sg.tolist(),
                ML=ML.tolist(), MP=MP.tolist(), boot=bs)
def word(x, Z, s):
    if s > 0.12: return "NO VERDICT (no power)"
    if abs(Z) <= 2: return "PASSES"
    if Z > 2 and x >= 0.12: return "STILL FAILS"
    if Z < -2 and x <= -0.12: return "FAILS LOW"
    return "NO VERDICT (over 2, offset < 0.12 dex)"
FS = (0.034, 0.0615); HS = (0.672, 0.686); FOOTS = ("canonical", "alt")
RES = dict(tag=TAG, sets={}, checks={})
P(f"CAG2 grade{(' ' + TAG) if TAG else ''}: per-cluster lensing mass vs form B (record's predictor, OCS1 route), Newton, LCDM baryon test; kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed")
def strip(d): return {k: v for k, v in d.items() if k != "boot"}
for sname, cls in SETS.items():
    R = dict(n=len(cls), cells={}, newton={}, lcdm={}, brackets={})
    for foot in FOOTS:
        for fs in FS:
            for h in HS:
                k = f"{foot}|{fs}|{h}"
                g = sample_stat(sname, cls, "B", fs, h, foot); g["word"] = word(g["L"], g["Z"], g["sL"]); R["cells"][k] = g
                if foot == "canonical":
                    for mod, dst in (("N", "newton"), ("L", "lcdm")):
                        gg = sample_stat(sname, cls, mod, fs, h); gg["word"] = word(gg["L"], gg["Z"], gg["sL"]); R[dst][k] = gg
    ws = {g["word"] for g in R["cells"].values()}; R["word"] = ws.pop() if len(ws) == 1 else "NO VERDICT (cells disagree)"
    R["foot_maxdiff"] = max(abs(R["cells"][f"alt|{fs}|{h}"]["L"] - R["cells"][f"canonical|{fs}|{h}"]["L"]) for fs in FS for h in HS)
    for dst in ("newton", "lcdm"):
        ws = {g["word"] for g in R[dst].values()}; R["word_" + dst] = ws.pop() if len(ws) == 1 else "NO VERDICT (cells disagree)"
    if not MUT:
        k0 = "canonical|0.034|0.672"
        for fs in FS:
            for h in HS:
                kk = f"canonical|{fs}|{h}"; br = {}
                br["stars_measured"] = sample_stat(sname, cls, "B", fs, h, mode="stars")
                br["gas_plus0.04"] = sample_stat(sname, cls, "B", fs, h, gas=0.04); br["gas_minus0.04"] = sample_stat(sname, cls, "B", fs, h, gas=-0.04)
                for b in br.values(): b["word"] = word(b["L"], b["Z"], b["sL"])
                c0 = R["cells"][kk]; br["median_Li"] = dict(L=c0["med"], sL=c0["sL"], Z=c0["med"] / c0["sL"]); br["median_Li"]["word"] = word(c0["med"], c0["med"] / c0["sL"], c0["sL"])
                lb = {}
                for yb in ((0.75, 0.95) if sname == "S3" else (0.85, 0.95)):
                    x = sample_stat(sname, cls, "L", fs, h, yb=yb); x["word"] = word(x["L"], x["Z"], x["sL"]); lb[f"Yb{yb}"] = x
                lb["stars_measured"] = sample_stat(sname, cls, "L", fs, h, mode="stars"); lb["stars_measured"]["word"] = word(lb["stars_measured"]["L"], lb["stars_measured"]["Z"], lb["stars_measured"]["sL"])
                R["brackets"][kk] = dict(formB={b: strip(v) for b, v in br.items()}, lcdm={b: strip(v) for b, v in lb.items()})
        flips = sorted({b for kk in R["brackets"] for b, v in R["brackets"][kk]["formB"].items() if v["word"] != R["word"]})
        R["fragile"] = flips
        lflips = sorted({b for kk in R["brackets"] for b, v in R["brackets"][kk]["lcdm"].items() if v["word"] != R["word_lcdm"]})
        R["fragile_lcdm"] = lflips
    c = R["cells"]["canonical|0.034|0.672"]
    P(f"\n== {sname} (n {len(cls)}): form B L_S {c['L']:+.3f} +- {c['sL']:.3f} (Z {c['Z']:+.1f}); median L_i {c['med']:+.3f}; rms L_i {c['rms'] if c['rms'] is None else round(c['rms'], 3)}")
    P(f"   form B cells: " + "; ".join(f"{k} {g['L']:+.3f}" for k, g in R["cells"].items() if k.startswith("canonical")) + f"; footing max |alt - canonical| {R['foot_maxdiff']:.1e}")
    P(f"   form B word {R['word']}" + (f"; FRAGILE via {R['fragile']}" if R.get("fragile") else ""))
    P(f"   Newton: " + "; ".join(f"{k.split('|',1)[1]} {g['L']:+.3f}" for k, g in R["newton"].items()) + f" -> {R['word_newton']}")
    P(f"   LCDM baryon test: " + "; ".join(f"{k.split('|',1)[1]} {g['L']:+.3f} (Z {g['Z']:+.1f})" for k, g in R["lcdm"].items()) + f" -> {R['word_lcdm']}" + (f"; FRAGILE via {R['fragile_lcdm']}" if R.get("fragile_lcdm") else ""))
    if not MUT:
        b = R["brackets"]["canonical|0.034|0.672"]
        P("   brackets (canonical 0.034 0.672): " + "; ".join(f"{k} {v['L']:+.3f}" for k, v in b["formB"].items()) + " | LCDM " + "; ".join(f"{k} {v['L']:+.3f}" for k, v in b["lcdm"].items()))
    RES["sets"][sname] = R
# ---------------- combination across independent samples (one entry per sample: S1, S2, S3, S4), central cell
K0 = "canonical|0.034|0.672"
def combine(names, key=K0, dst="cells"):
    v = np.array([RES["sets"][n][dst][key]["L"] for n in names]); s = np.array([RES["sets"][n][dst][key]["sL"] for n in names]); w = 1 / s ** 2
    m = float((w * v).sum() / w.sum()); sm = float(1 / math.sqrt(w.sum())); return dict(L=m, sL=sm, Z=m / sm)
INDEP = ["S1", "S2", "S3", "S4"]
RES["combined"] = {k: combine(INDEP, k) for k in RES["sets"]["S1"]["cells"]}
RES["combined_lcdm"] = {k: combine(INDEP, k, "lcdm") for k in RES["sets"]["S1"]["lcdm"]}
RES["combined_newton"] = {k: combine(INDEP, k, "newton") for k in RES["sets"]["S1"]["newton"]}
pw = [n for n in INDEP if RES["sets"][n]["cells"][K0]["sL"] <= 0.12]
words = {n: RES["sets"][n]["word"] for n in INDEP}
cmb = RES["combined"][K0]
if len(pw) >= 2 and all(words[n] == "STILL FAILS" for n in pw) and all(RES["combined"][k]["L"] >= 0.12 and RES["combined"][k]["Z"] > 3 for k in RES["combined"]): ans = "GAP GENERAL"
elif any(words[n] == "PASSES" and RES["sets"][n]["cells"][K0]["L"] < 0.08 for n in pw): ans = "GAP NOT GENERAL"
else: ans = "MIXED"
RES["answer"] = ans; RES["samples_with_power"] = pw
RES["size"] = "same size as ESH1" if abs(cmb["L"] - 0.24) <= 0.10 else "not the same size as ESH1"
P(f"\n== combined (S1-S4, inverse variance): form B " + "; ".join(f"{k} {v['L']:+.3f} +- {v['sL']:.3f}" for k, v in RES["combined"].items() if k.startswith("canonical")))
P(f"   LCDM baryon test combined {RES['combined_lcdm'][K0]['L']:+.3f} +- {RES['combined_lcdm'][K0]['sL']:.3f}; Newton {RES['combined_newton'][K0]['L']:+.3f}")
P(f"   samples with power {pw}; words {words}")
P(f"   ANSWER: {ans}; {RES['size']} (combined {cmb['L']:+.3f} vs ESH1 +0.24)")
# ---------------- trends (form B, central cell)
def boot_slope(x, y, nb=2000):
    x, y = np.asarray(x, float), np.asarray(y, float); m = np.isfinite(x) & np.isfinite(y); x, y = x[m], y[m]
    b = np.polyfit(x, y, 1)[0]; rng = np.random.default_rng(13); bs = []
    for _ in range(nb):
        i = rng.integers(0, len(x), len(x))
        if np.ptp(x[i]) > 0: bs.append(np.polyfit(x[i], y[i], 1)[0])
    return dict(slope=float(b), s=float(np.std(bs)), Z=float(b / np.std(bs)), n=int(len(x)))
def split_diff(sname, cls, sel, nb=2000):
    a = [c for c, s in zip(cls, sel) if s]; b = [c for c, s in zip(cls, sel) if not s]
    ga = sample_stat(sname, a, "B", 0.034, 0.672); gb = sample_stat(sname, b, "B", 0.034, 0.672, seed=12)
    d = ga["L"] - gb["L"]; sd = float(np.std(ga["boot"][:nb] - gb["boot"][:nb])); return dict(La=ga["L"], na=len(a), Lb=gb["L"], nb=len(b), d=d, s=sd, Z=d / sd)
TR = {}
if not MUT:
    for sname in ("S1", "S2", "S3"):
        cls = SETS[sname]; g = RES["sets"][sname]["cells"][K0]; Li = [np.nan if v is None else v for v in g["Li"]]
        mg = [math.log10(spec_of(sname, c)["Mg"]) for c in cls]; zz = [c["z"] for c in cls]
        TR[sname] = dict(mass=boot_slope(mg, Li), z=boot_slope(zz, Li))
    S2c = SETS["S2"]
    TR["S2"]["DBCG"] = split_diff("S2", S2c, [(c["DBCG_kpc"] or 0) < 20 * c["r500"] for c in S2c])
    TR["S2"]["K0"] = split_diff("S2", S2c, [(c["K0"] or 1e9) < 70 for c in S2c])
    TR["S3"]["xray_vs_himag"] = split_diff("S3", SETS["S3"], [not c["hi_mag"] for c in SETS["S3"]])
    s4 = SETS["S4"]; mmed = np.median([c["Mgas"] for c in s4]); zmed = np.median([c["z"] for c in s4])
    TR["S4"] = dict(mass_halves=split_diff("S4", s4, [c["Mgas"] >= mmed for c in s4]), z_halves=split_diff("S4", s4, [c["z"] >= zmed for c in s4]))
    # radius: CCCP common clusters, sphere r500 (M13) vs cylinders 0.5 and 1.0 Mpc (H15); CLASH r2500 vs r500
    ks = {c["key"] for c in S2p}; com = [c for c in S2 if c["key"] in ks]; comp = [c for c in S2p if c["key"] in {x["key"] for x in com}]
    a = sample_stat("S2", com, "B", 0.034, 0.672); b05 = sample_stat("S2p05", comp, "B", 0.034, 0.672); b10 = sample_stat("S2p10", comp, "B", 0.034, 0.672)
    c3a = RES["sets"]["S3"]["cells"][K0]; c3b = RES["sets"]["S3_r500"]["cells"][K0]
    TR["radius"] = dict(CCCP_common_n=len(com), sphere_r500=a["L"], s_r500=a["sL"], cyl_0p5=b05["L"], s_0p5=b05["sL"], cyl_1p0=b10["L"], s_1p0=b10["sL"],
                        d_1p0_minus_0p5=b10["L"] - b05["L"], s_d=float(np.std(b10["boot"] - b05["boot"])),
                        CLASH_r2500=c3a["L"], CLASH_r500=c3b["L"], CLASH_d=c3b["L"] - c3a["L"], CLASH_sd=float(np.std(RES["sets"]["S3_r500"]["cells"][K0]["boot"] - c3a["boot"])))
    TR["radius"]["Z_cccp"] = TR["radius"]["d_1p0_minus_0p5"] / TR["radius"]["s_d"]; TR["radius"]["Z_clash"] = TR["radius"]["CLASH_d"] / TR["radius"]["CLASH_sd"]
    P("\n== trends (form B, canonical 0.034 0.672; called at |Z| > 3)")
    for sname, t in TR.items(): P(f"   {sname}: " + json.dumps({k: {kk: (round(vv, 3) if isinstance(vv, float) else vv) for kk, vv in v.items()} if isinstance(v, dict) else round(v, 3) for k, v in t.items()}))
    RES["trends"] = TR
# ---------------- checks (central run only)
if not MUT:
    ek = DS["_ek_all"]; rat = [ (e["Mgas500"] / (500 * rho_c(e["z"], 0.28) * 4 / 3 * math.pi * (e["r500MT_kpc"] / 1e3) ** 3 / 1e14)) / e["fgas_tab"] for e in ek if e["fgas_tab"] > 0]
    ka1a = float(np.median(np.abs(np.array(rat) - 1))); check("KA1a", ka1a < 0.05, f"XXL f_gas recomputed from Eckert's r500,MT and M_gas,500 vs tabulated: median |ratio - 1| {ka1a:.3f} (n {len(rat)})")
    fg = sum(c["Mgas"] for c in S2) / sum(c["M_lens"] for c in S2); check("KA1b", abs(fg - 0.12) <= 0.02, f"CCCP sum M_Gas / sum M_WL = {fg:.3f} vs Mahdavi's 0.12 +- 0.01")
    # KA2: ESH1 H-A equal-weight level with this wrapper
    E = json.load(open(os.path.join(ESH, "esh1_results.json")))["sets"]["H_all63"]; Rd = np.array(E["R"]); dd = np.array(E["d"]); sd = np.array(E["s"])
    CL = [c for c in json.load(open(os.path.join(ESH, "esh1_clusters.json")))["clusters"] if c["flag"] == "assoc" and c["MGAS500"] > 0]
    pred = np.zeros_like(Rd)
    for c in CL:
        z = c["cat_z"]; q = F.qd(z, 0.672); mg = c["MGAS500"] * 1e11 * 10 ** 0.005
        o = formb(mg / 1e14, c["R500_kpc"] / 1e3, c["R500_kpc"] / 1e3, z, 0.034, 0.672)
        pred += q * np.exp(np.interp(np.log(q * Rd), np.log(NS["RF"]), np.log(o["DB"])))
    pred /= len(CL); m = (Rd >= 1.9) & (Rd <= 3.05); w = 1 / sd[m] ** 2; pm = (w * pred[m]).sum() / w.sum(); dm = (w * dd[m]).sum() / w.sum()
    Lka2 = math.log10(dm / pm); Lesh = E["brackets"]["canonical|0.034|0.672"]["equal_w"]["out"]["L"]
    check("KA2", abs(Lka2 - Lesh) <= 0.015, f"ESH1 H-A equal-weight L_out with this wrapper {Lka2:+.3f} vs ESH1 stored {Lesh:+.3f} (n {len(CL)}; reduced shear omitted here)")
    # KA3: projection of an NFW vs analytic projected mass
    M200, cc, zz = 8.0, 4.0, 0.25; r200 = r_delta(M200, zz, 200); rs = r200 / cc; mfun = lambda x: math.log(1 + x) - x / (1 + x)
    rho = M200 * 1e14 / (4 * math.pi * rs ** 3 * mfun(cc)) / ((RG / rs) * (1 + RG / rs) ** 2) * MSUN / MPC ** 3
    rho = np.where(RG <= 30, rho, 0); Sig = NS["project_floor"](rho) / KG; ds = NS["dsig_from_sig"](Sig * KG) / KG
    def g2(x): return (np.log(x / 2) + (2 / np.sqrt(1 - x * x) * np.arctanh(np.sqrt((1 - x) / (1 + x))) if x < 1 else 2 / np.sqrt(x * x - 1) * np.arctan(np.sqrt((x - 1) / (x + 1)))))
    errs = []
    for Rr in (0.5, 1.0):
        num = math.pi * (Rr * 1e6) ** 2 * float(np.exp(np.interp(math.log(Rr), np.log(NS["RF"]), np.log(Sig + ds)))) / 1e14
        ana = M200 / mfun(cc) * g2(Rr / rs); errs.append(abs(num / ana - 1))
    check("KA3", max(errs) < 0.01, f"record projection of an NFW (M200 8e14, c 4, truncated 30 Mpc) vs analytic projected mass at 0.5 / 1 Mpc: |rel| {errs[0]:.4f} / {errs[1]:.4f}")
    o = formb(0.8, 1.2, 1.2, 0.25, 0.034, 0.672); Mi = np.interp(1.2 * o["q"], RG, o["Mt"]) / o["q"] / 1e14
    check("KA4", abs(m3d(o, "B", 1.2) / Mi - 1) < 0.01, f"m3d vs direct interpolation of baryon + cold arrays: {m3d(o, 'B', 1.2):.4f} vs {Mi:.4f}")
    # extra (not frozen): our NFW at Umetsu's own r2500 reproduces his M2500
    ex = [nfw_M(r_delta(c["M2500_U16"], c["z"], 2500, 0.27), c["M200c"], c["c200c"], c["z"], 0.27) / c["M2500_U16"] - 1 for c in S3]
    P(f"EXTRA: NFW(M200c, c200c) at Umetsu's r2500 vs his M2500: median {np.median(ex):+.3f}, max |.| {np.max(np.abs(ex)):.3f}")
    RES["extra_nfw_check"] = dict(median=float(np.median(ex)), maxabs=float(np.max(np.abs(ex))))
RES["checks"] = CHK
# per-cluster table for the record
for sname, R in RES["sets"].items():
    c = R["cells"][K0]; R["per_cluster"] = [dict(name=x["name"], z=x["z"], M_lens=ml, M_formB=mp, L=li, sig=sg) for x, ml, mp, li, sg in zip(SETS[sname], c["ML"], c["MP"], c["Li"], c["sig"])]
    for d in (R["cells"], R["newton"], R["lcdm"]):
        for k in d: d[k] = strip(d[k])
for k in RES.get("trends", {}).get("radius", {}): pass
json.dump(RES, open(os.path.join(HERE, f"cag2_results{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"cag2{TAG}.out"), "w").write("\n".join(LOG) + "\n")

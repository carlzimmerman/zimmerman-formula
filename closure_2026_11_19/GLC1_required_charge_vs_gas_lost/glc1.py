#!/usr/bin/env python3
"""GLC1 (FROZEN_CRITERIA.md + AMENDMENTS.md): the REQUIRED cold dark energy charge C_req = M_lens - M_b,ret per object, its ratio
q = C_req / C_rec to the record's form B charge, and the depletion d = M_b,ret / (f_cosmic M_total). Fits q = d^-p per scale with d
from a NON-lensing total mass (d_nl); d_lens is reported only (it is an algebraic identity, KA6). Proxy screen, LCDM same rules.
Reuses read-only: CAG2's grader (LoCuSS, CCCP, CLASH, XXL), CAG5's grader (SPT x HST, eFEDS), SBC1's measured-stars rules.
    python3 -I glc1.py            -> glc1_results.json, glc1.out
    python3 -I glc1.py --mutate   -> glc1_results_MUTATE.json, glc1_MUTATE.out   (d_nl shuffled within each per-object sample, seed 23)
kappa = 1/2 and X FITTED; cold dark energy is a gravitating field component, never a particle; not theory closed."""
import os, sys, json, math, re, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import numpy as np
from scipy.stats import spearmanr
T0 = time.time()
MUT = "--mutate" in sys.argv; BR = next((a[2:] for a in sys.argv if a in ("--imf1.78", "--icl40")), None)
FSX = {None: 1.0, "imf1.78": 10 ** 0.25, "icl40": 1.40 / 1.07}[BR]
TAG = "_MUTATE" if MUT else (f"_{BR}" if BR else "")
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); ROOT = os.path.dirname(UP)
EXT = os.path.join(ROOT, "_external_data", "cag2")
sys.path.insert(0, os.path.join(UP, "SBC1_cluster_stellar_budget")); import sbc1_stars as ST; sys.path.pop(0)
LOG = []; CHK = {}
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def check(n, ok, t): CHK[n] = bool(ok); P(f"{n} {'PASS' if ok else 'FAIL'}: {t}")
def ro_exec(path, cut, name):
    src = open(path).read(); src = src[:src.index(cut)]; argv = sys.argv; sys.argv = [path]
    ns = {"__file__": path, "__name__": name}; exec(compile(src, name, "exec"), ns); sys.argv = argv; return ns
FC = 0.157; XNAT = 5.2715; LN10 = math.log(10)
PG = np.round(np.arange(-3.0, 6.0001, 0.01), 4)          # p grid
def mstar(M, z): return ST.mstar_a22(M, z, 0.07, 1.0) * FSX     # SBC1 primary rule (A22c + 7 % ICL, Chabrier); FSX = bracket
P(f"GLC1{(' ' + TAG) if TAG else ''}: required cold dark energy charge vs gas lost; kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed")
# ====================================================================================== graders (read only)
D2 = ro_exec(os.path.join(UP, "CAG2_per_cluster_lensing_amplitude", "cag2_grade.py"), "RES = dict(tag=TAG, sets={}, checks={})", "cag2_ro")
C5P = os.path.join(UP, "CAG5_efeds_spt_lensing_amplitude", "cag5_grade.py")
D5 = ro_exec(C5P, "RES = dict(tag=TAG, checks=CHK)", "cag5_ro"); _t5 = open(C5P).read()
for a_, b_ in (("MPIV = ", 'P("\\n== E1 eFEDS'), ("def s1_eval", "S1R = {}")):
    exec(compile(_t5[_t5.index(a_):_t5.index(b_)], "cag5_ro_defs", "exec"), D5)
formb, m3d, shape_ratio, r_delta, rho_c = D2["formb"], D2["m3d"], D2["shape_ratio"], D2["r_delta"], D2["rho_c"]
# ====================================================================================== extra on-disk columns (proxies)
def num(s):
    m = re.search(r"[-+]?\d+\.?\d*", s.replace("$", "")); return float(m.group(0)) if m else None
LOC = {}
for line in open(os.path.join(EXT, "src_1901.11276", "sr_obs_table.tex")):
    f = [x.strip() for x in line.split("&")]
    if len(f) == 10 and re.match(r"^[A-Z]", f[0]) and f[0] != "Name":
        LOC[f[0]] = dict(T=num(f[2]), LKBCG=(num(f[7]) if "--" not in f[7] else None), LKtot=(num(f[8]) if "--" not in f[8] else None),
                         lam=(num(f[9].split("\\")[0]) if "--" not in f[9] else None))
CT = {}
for line in open(os.path.join(EXT, "src_1210.3689", "table1.tex")):
    f = [x.strip() for x in line.replace("\\\\", "").split("&")]
    if len(f) >= 10 and re.match(r"^[A-Z0-9]", f[0]): CT[f[0]] = num(f[9])
CH = {}
for line in open(os.path.join(EXT, "src_1210.3689", "table2.tex")):
    f = [x.strip() for x in line.split("&")]
    if len(f) >= 10 and re.match(r"^[A-Z0-9]", f[0]):
        m = re.findall(r"[-+]?\d+\.?\d*", f[4].replace("$", "")); CH[f[0]] = (float(m[0]), float(m[1])) if len(m) >= 2 else None
EK = {f"XLSSC {e['n']:03d}": e for e in D2["DS"]["_ek_all"]}
# ====================================================================================== per-object rows
def row(sample, name, z, ML, eL, MN, MB, dnl, proxies, eg=0.0, Mnl_ap=None, extra=None):
    C = MB - MN; r = dict(sample=sample, name=name, z=z, ML=ML, eL=eL, MN=MN, MB=MB, Crec=C, k=C / MN, Creq=ML - MN, q=(ML - MN) / C,
                          qX=(ML - MN) / (XNAT * MN), dlens=MN / (FC * ML) if ML > 0 else None, dnl=dnl, prox=proxies, Mnl_ap=Mnl_ap,
                          sig=math.hypot(eL / max(ML, 1e-9), eg) / LN10)
    if extra: r.update(extra)
    return r
ROWS = {}
def cag2_rows(h=0.672, foot="canonical", base=False):
    out = {}
    S1 = D2["S1"]; fs1 = {}
    for c in S1:
        lk = LOC.get(c["name"], {}).get("LKtot") or c.get("LK")
        fs1[c["name"]] = (0.75 * lk * 1e12 * 1.07 * FSX / (c["Mgas"] * 1e14)) if lk else None
    med1 = float(np.median([v for v in fs1.values() if v is not None]))
    R = []
    for c in S1:
        fs = 0.034 if base else (fs1[c["name"]] if fs1[c["name"]] is not None else med1)
        sp = D2["spec_of"]("S1", c); o = formb(sp["Mg"], sp["Rg"], sp["R500"], c["z"], fs, h, foot)
        lo = LOC.get(c["name"], {})
        R.append(row("LoCuSS", c["name"], c["z"], c["M_lens"], c["e_lens"], m3d(o, "N", sp["ap"]), m3d(o, "B", sp["ap"]), None,
                     dict(fstar=fs, T=lo.get("T"), LKBCG=lo.get("LKBCG"), BCGfrac=(lo["LKBCG"] / lo["LKtot"]) if lo.get("LKBCG") and lo.get("LKtot") else None,
                          lam=lo.get("lam"), z=c["z"]), eg=c["e_gas"] / c["Mgas"]))
    out["LoCuSS"] = R; R = []
    for c in D2["S2"]:
        fs = 0.034 if base else mstar(c["M_lens"] * 1e14, c["z"]) / (c["Mgas"] * 1e14)
        sp = D2["spec_of"]("S2", c); o = formb(sp["Mg"], sp["Rg"], sp["R500"], c["z"], fs, h, foot)
        mh = CH.get(c["name"]) or CH.get(" " + c["name"]); mh = mh[0] if mh else None
        dnl = c["Mgas"] * (1 + fs) / (FC * mh) if mh else None
        R.append(row("CCCP", c["name"], c["z"], c["M_lens"], c["e_lens"], m3d(o, "N", sp["ap"]), m3d(o, "B", sp["ap"]), dnl,
                     dict(fstar=fs, T=CT.get(c["name"]), K0=c["K0"], DBCG=c["DBCG_kpc"], z=c["z"]), eg=c["e_gas"] / c["Mgas"], Mnl_ap=mh))
    out["CCCP"] = R; R = []
    for c in D2["S3"]:
        sr = shape_ratio(c["r2500X"], c["r500X"])
        fs = 0.034 if base else mstar(c["M500_U16"] * 1e14, c["z"]) / (c["Mgas2500"] * sr * 1e14)
        sp = D2["spec_of"]("S3", c); o = formb(sp["Mg"], sp["Rg"], sp["R500"], c["z"], fs, h, foot)
        M2500X = 2500 * rho_c(c["z"]) * 4 / 3 * math.pi * c["r2500X"] ** 3 / 1e14
        R.append(row("CLASH", c["name"], c["z"], c["M_lens"], c["e_lens"], m3d(o, "N", sp["ap"]), m3d(o, "B", sp["ap"]),
                     c["Mgas2500"] * (1 + fs) / (FC * M2500X), dict(fstar=fs, himag=float(c["hi_mag"]), z=c["z"]), eg=c["e_gas"] / c["Mgas2500"], Mnl_ap=M2500X))
    out["CLASH"] = R; R = []
    for c in D2["S4"]:
        fs = 0.034 if base else mstar(c["M500MT"] * 1e14, c["z"]) / (c["Mgas"] * 1e14)
        sp = D2["spec_of"]("S4", c); o = formb(sp["Mg"], sp["Rg"], sp["R500"], c["z"], fs, h, foot)
        R.append(row("XXL", c["name"], c["z"], c["M_lens"], c["e_lens"], m3d(o, "N", sp["ap"]), m3d(o, "B", sp["ap"]),
                     c["Mgas"] * (1 + fs) / (FC * c["M500MT"]), dict(fstar=fs, T=EK[c["name"]]["T"], z=c["z"]), eg=c["e_gas"] / c["Mgas"],
                     Mnl_ap=c["M500MT"], extra=dict(Mgas=c["Mgas"])))
    out["XXL"] = R; R = []
    CL = [c for c in json.load(open(os.path.join(UP, "ESH1_erass1_independent_shear_outer", "esh1_clusters.json")))["clusters"] if c["flag"] == "assoc" and c["MGAS500"] > 0]
    for c in CL:
        z = c["cat_z"]; r5 = r_delta(c["M500WL"], c["z"], 500); R5e = c["R500_kpc"] / 1e3; mg = c["MGAS500"] * 1e11 * 10 ** 0.005 / 1e14
        fs = 0.034 if base else mstar(c["M500cat"] * 1e13, z) / (mg * 1e14)
        o = formb(mg, R5e, R5e, z, fs, h, foot)
        R.append(row("ESH1", c["name"], z, c["M500WL"], 0.0, m3d(o, "N", r5), m3d(o, "B", r5), mg * (1 + fs) / (FC * c["M500cat"] / 10),
                     dict(fstar=fs, lam=c["lam"], z=z), Mnl_ap=c["M500cat"] / 10, extra=dict(Mgas=mg)))
    out["ESH1"] = R; R = []
    XC = json.load(open(os.path.join(UP, "SBC1_cluster_stellar_budget", "sbc1_stars.json")))["xcop"]["per"]
    for n, c in XC.items():
        fs = 0.034 if base else c["fs_primary"] * FSX; M5 = c["M500"] / 1e14; r5 = r_delta(M5, c["z"], 500); mg = c["Mgas500"] / 1e14
        o = formb(mg, r5, r5, c["z"], fs, h, foot)
        R.append(row("X-COP (HSE, identity only)", n, c["z"], M5, 0.0, m3d(o, "N", r5), m3d(o, "B", r5), mg * (1 + fs) / (FC * M5), dict(fstar=fs, z=c["z"]), Mnl_ap=M5))
    out["X-COP"] = R
    return out
# SPT x HST (band, Delta Sigma linear)
SP = json.load(open(os.path.join(UP, "CAG5_efeds_spt_lensing_amplitude", "cag5_spt.json"))); S5 = []
for n in SP["matched"]:
    s = SP["schrabback"][n]; c = SP["chiu2018"][n]; tab = "T7" if "T7" in s else "T9"
    S5.append(dict(name=n, z=c["z"], M500SZ=c["M500"], MICM=c["MICM"], Mstar=c["Mstar"], MWL=s[tab]["M500"] * 1e14, sMWL=s[tab]["sM500"] * 1e14,
                   B=(0.5, 1.5) if tab == "T7" else (0.5, 0.9)))
MEDR = float(np.median([c["Mstar"] / c["MICM"] for c in S5 if c["Mstar"]]))
def spt_rows(h=0.672, base=False):
    R = []
    for c in S5:
        fs = 0.034 if base else ((c["Mstar"] / c["MICM"]) if c["Mstar"] else MEDR) * 1.07 * FSX
        z = c["z"]; R5 = D5["r500"](c["M500SZ"], z); Bd = D5["band"](*c["B"]); o = D5["formb_band"](c["MICM"], R5, z, fs, h, Bd)
        dd = D5["nfw_band"](c["MWL"], z, Bd, "diemer19") if c["MWL"] > 0 else -D5["nfw_band"](-c["MWL"], z, Bd, "diemer19")
        r = dict(sample="SPT", name=c["name"], z=z, ML=c["MWL"] / 1e14, eL=c["sMWL"] / 1e14, DSd=dd, DSN=o["N"], DSB=o["B"],
                 q=(dd - o["N"]) / (o["B"] - o["N"]), k=(o["B"] - o["N"]) / o["N"], dnl=c["MICM"] * (1 + fs) / (FC * c["M500SZ"]),
                 Mnl_ap=c["M500SZ"] / 1e14, prox=dict(fstar=fs, z=z), sig=abs(c["sMWL"] / c["MWL"]) / LN10, Bd=Bd)
        r["qX"] = None; r["dlens"] = o["N"] / (FC * dd) if dd > 0 else None
        R.append(r)
    return R
def spt_meq_grid(R, d_override=None):
    """M_eq(p) [1e14] for each SPT cluster on PG (NFW band inversion as CAG5)."""
    G = []
    for i, r in enumerate(R):
        d = r["dnl"] if d_override is None else d_override[i]
        cand = r["DSN"] + (r["DSB"] - r["DSN"]) * d ** (-PG)
        # invert on a coarse log grid of band values then interpolate (monotone NFW band in mass)
        Ms = np.logspace(12.5, 16.3, 120); bands = np.array([D5["nfw_band"](m, r["z"], r["Bd"], "diemer19") for m in Ms])
        G.append(10 ** np.interp(np.log10(cand), np.log10(bands), np.log10(Ms)) / 1e14)
    return np.array(G)
# ====================================================================================== p estimation
def LS_curve(ML, MN, C, d):   # mass apertures: L_S(p) on PG, for index arrays
    pred = MN[:, None] + C[:, None] * d[:, None] ** (-PG[None, :]); return np.log10(ML.sum() / pred.sum(0))
def root(Lc):
    s = np.sign(Lc); i = np.where(s[:-1] * s[1:] <= 0)[0]
    if len(i) == 0: return None
    j = i[0]; a, b = Lc[j], Lc[j + 1]
    return float(PG[j] + (PG[j + 1] - PG[j]) * (a / (a - b) if a != b else 0.0))
def fit_p(ML, MN, C, d, meq=None, nb=2000, seed=11):
    """meq: optional (n, len(PG)) predicted masses (band samples); else mass-aperture model."""
    def curve(idx):
        if meq is not None: return np.log10(ML[idx].sum() / meq[idx].sum(0))
        return LS_curve(ML[idx], MN[idx], C[idx], d[idx])
    n = len(ML); all_ = np.arange(n); p0 = root(curve(all_)); rng = np.random.default_rng(seed); ps = []; miss = 0
    for _ in range(nb):
        r = root(curve(rng.integers(0, n, n)))
        if r is None: miss += 1
        else: ps.append(r)
    L0 = curve(all_); Lp = lambda p: float(np.interp(p, PG, L0))
    sp = float(np.std(ps)) if len(ps) > 10 else None
    if miss > 0.16 * nb: sp = None   # root missing in > 16 % of draws: no power
    return dict(p=p0, s=sp, n=n, miss=miss, L_p0=Lp(0.0), L_p1=Lp(1.0), dmed=float(np.median(d)), qsum=None)
def chi2_obj(ML, sig, predfun):
    ok = (ML > 0) & (sig < 0.5); s2 = sig[ok] ** 2 + 0.10 ** 2
    return float((((np.log10(ML[ok]) - np.log10(predfun()[ok])) ** 2) / s2).sum()), int(ok.sum())
def judge(fp):
    p, s = fp["p"], fp["s"]
    if p is None or s is None or s > 0.5: return dict(power=False, H0="no power", H1="no power")
    def w(c):
        z = abs(p - c) / s; return "consistent" if z <= 2 else ("excluded" if z > 3 else "strained (2-3 sigma)")
    out = dict(power=True, H0=w(0.0), H1=w(1.0), Z0=p / s, Z1=(p - 1) / s)
    if abs(p) < 0.5 * s and abs(p - 1) < 0.5 * s: out["note"] = "cannot tell"
    return out
# ====================================================================================== run
RES = dict(tag=TAG, checks=CHK, scales={}, reported={}, identity={}, proxies={}, lcdm={}, perobj={}, galaxies={})
# ---- known-answer checks (base f* 0.034)
CHECKS = not MUT and not BR
if CHECKS:
    B2 = cag2_rows(base=True)
    def LS(R): return math.log10(sum(r["ML"] for r in R) / sum(r["MB"] for r in R))
    check("KA1", abs(LS(B2["LoCuSS"]) - 0.0158) <= 0.001, f"LoCuSS base L_S {LS(B2['LoCuSS']):+.4f} vs CAG2 +0.0158")
    check("KA4", abs(LS(B2["ESH1"]) - 0.206) <= 0.002, f"ESH1 62 clusters base L_S {LS(B2['ESH1']):+.4f} vs CAG2 A4 +0.206")
    Rb = spt_rows(base=True); Mb_ = [D5["m_eq"](r["DSB"], r["z"], r["Bd"], "diemer19") / 1e14 for r in Rb]
    lb = math.log10(sum(r["ML"] for r in Rb) / sum(Mb_)); check("KA5", abs(lb - 0.0075) <= 0.001, f"SPT base L_S {lb:+.4f} vs CAG5 +0.0075")
    e0 = D5["e1_cell"](2e14, 0.35, 0.034, 0.672)["B"]["L"]; check("KA2", abs(e0 - 0.4398) <= 0.002, f"eFEDS pivot base {e0:+.4f} vs CAG5 +0.4398")
    Ba = cag2_rows(base=True, foot="alt"); fa = max(abs(a["MB"] - b["MB"]) / b["MB"] for a, b in zip(Ba["CCCP"], B2["CCCP"]))
    P(f"footings: CCCP alt vs canonical max rel |dM_B| {fa:.1e}"); CHK["KF"] = fa
ROWS = cag2_rows(); ROWS["SPT"] = spt_rows()
if CHECKS:
    sb = dict(LoCuSS=-0.0216, CCCP=-0.0223, CLASH=-0.0406, XXL=-0.0249)
    ok = all(abs(math.log10(sum(r["ML"] for r in ROWS[k]) / sum(r["MB"] for r in ROWS[k])) - v) <= 0.002 for k, v in sb.items())
    Ms_ = [D5["m_eq"](r["DSB"], r["z"], r["Bd"], "diemer19") / 1e14 for r in ROWS["SPT"]]
    ls = math.log10(sum(r["ML"] for r in ROWS["SPT"]) / sum(Ms_))
    check("KA3a", ok and abs(ls + 0.0182) <= 0.002, "p = 0 with measured stars = SBC1: " + ", ".join(
        f"{k} {math.log10(sum(r['ML'] for r in ROWS[k]) / sum(r['MB'] for r in ROWS[k])):+.4f}" for k in sb) + f", SPT {ls:+.4f}")
# ---- KA6 identity
mx = 0.0
for k in ("LoCuSS", "CCCP", "CLASH", "XXL", "ESH1", "X-COP"):
    for r in ROWS[k]:
        if r["dlens"]: mx = max(mx, abs(r["q"] - (1 / (FC * r["dlens"]) - 1) / r["k"]) / abs(r["q"]))
if CHECKS: check("KA6", mx < 1e-9, f"q = (1/(f_c d_lens) - 1)/k holds to max rel {mx:.1e} on every mass-aperture object")
# ---- MUTATE
if MUT:
    rng = np.random.default_rng(23)
    for k in ("CCCP", "CLASH", "XXL", "ESH1", "SPT"):
        good = [r for r in ROWS[k] if r["dnl"] is not None]; perm = rng.permutation(len(good)); ds = [good[i]["dnl"] for i in perm]
        for r, d in zip(good, ds): r["dnl"] = d
# ---- per-scale fits
def arr(R, key): return np.array([r[key] for r in R], dtype=float)
P("\n== Per-object samples: required charge q = C_req / C_rec and depletion (h 0.672, canonical, SBC1 primary stars)")
SC = {}
for k in ("LoCuSS", "CCCP", "CLASH", "XXL", "ESH1", "X-COP"):
    R = ROWS[k]; ML, MN, MB = arr(R, "ML"), arr(R, "MN"), arr(R, "MB"); C = MB - MN
    qS = (ML.sum() - MN.sum()) / C.sum(); dl = MN.sum() / (FC * ML.sum())
    dn = [r["dnl"] for r in R if r["dnl"] is not None]
    o = dict(n=len(R), q_sum=qS, qX_sum=(ML.sum() - MN.sum()) / (XNAT * MN.sum()), k_med=float(np.median(C / MN)), dlens_sum=dl,
             dnl_med=float(np.median(dn)) if dn else None, fstar_med=float(np.median([r["prox"]["fstar"] for r in R])),
             q_med=float(np.median(arr(R, "q"))), L_p0=math.log10(ML.sum() / MB.sum()))
    if dn and k != "X-COP":
        d = arr(R, "dnl"); o["fit"] = fit_p(ML, MN, C, d); o["judge"] = judge(o["fit"])
        c0, n0 = chi2_obj(ML, arr(R, "sig"), lambda: MN + C); c1, _ = chi2_obj(ML, arr(R, "sig"), lambda: MN + C / d)
        o["chi2_p0"], o["chi2_p1"], o["n_chi2"] = c0, c1, n0
        Mnl = arr(R, "Mnl_ap"); o["lcdm_total"] = math.log10(ML.sum() / Mnl.sum())
        if k in ("XXL", "ESH1"):
            med = np.median(arr(R, "Mgas")); hv = {}
            for nm, sel in (("high-gas half", arr(R, "Mgas") >= med), ("low-gas half", arr(R, "Mgas") < med)):
                f_ = fit_p(ML[sel], MN[sel], C[sel], d[sel]); hv[nm] = dict(fit=f_, judge=judge(f_), q_sum=(ML[sel].sum() - MN[sel].sum()) / C[sel].sum(),
                                                                         dnl_med=float(np.median(d[sel])), dlens_sum=MN[sel].sum() / (FC * ML[sel].sum()))
            o["halves"] = hv
    SC[k] = o
# SPT
R = ROWS["SPT"]; ML = arr(R, "ML"); d = arr(R, "dnl"); G = spt_meq_grid(R)
DSd, DSN, DSB = arr(R, "DSd"), arr(R, "DSN"), arr(R, "DSB")
o = dict(n=len(R), q_sum=(DSd.sum() - DSN.sum()) / (DSB.sum() - DSN.sum()), k_med=float(np.median((DSB - DSN) / DSN)),
         dlens_sum=DSN.sum() / (FC * DSd.sum()), dnl_med=float(np.median(d)), fstar_med=float(np.median([r["prox"]["fstar"] for r in R])),
         q_med=float(np.median(arr(R, "q"))))
o["fit"] = fit_p(ML, None, None, d, meq=G); o["judge"] = judge(o["fit"])
i0, i1 = int(np.argmin(abs(PG))), int(np.argmin(abs(PG - 1)))
c0, n0 = chi2_obj(ML, arr(R, "sig"), lambda: G[:, i0]); c1, _ = chi2_obj(ML, arr(R, "sig"), lambda: G[:, i1])
o["chi2_p0"], o["chi2_p1"], o["n_chi2"] = c0, c1, n0; o["lcdm_total"] = math.log10(ML.sum() / arr(R, "Mnl_ap").sum()); o["L_p0"] = float(np.log10(ML.sum() / G[:, i0].sum()))
SC["SPT"] = o
# eFEDS (relation level; draws)
EF = {}
for (M, z) in ([(2e14, 0.35)] if MUT else [(5e13, 0.35), (1e14, 0.35), (2e14, 0.35), (5e14, 0.35), (2e14, 0.15), (2e14, 0.6), (2e14, 0.9)]):
    G0 = D5["G0"]; mg0 = D5["Mg_rel"](M, z, G0["Ag"], G0["Bg"], G0["gg"], G0["dg"]); fs = mstar(M, z) / mg0
    e = D5["e1_cell"](M, z, fs, 0.672); LB, LN = e["B"]["L"], e["N"]["L"]
    q0 = (1 - 10 ** -LN) / (10 ** -LB - 10 ** -LN); d0 = mg0 * (1 + fs) / (FC * M)
    mgd = np.array([D5["Mg_rel"](M, z, a, b, g, dd) for a, b, g, dd in zip(D5["DR"]["Ag"], D5["DR"]["Bg"], D5["DR"]["gg"], D5["DR"]["dg"])])
    qd = (1 - 10 ** -e["N"]["draws"]) / (10 ** -e["B"]["draws"] - 10 ** -e["N"]["draws"]); dd_ = mgd * (1 + fs) / (FC * M)
    okd = (qd > 0) & (dd_ < 1); pd = np.log(qd[okd]) / np.log(1 / dd_[okd]); p0 = math.log(q0) / math.log(1 / d0) if q0 > 0 and d0 < 1 else None
    fp = dict(p=p0, s=float(np.std(pd)) if okd.mean() > 0.84 else None, n=1, L_p0=LB, dmed=d0)
    EF[f"{M:.0e}|{z}"] = dict(M500=M, z=z, fstar=fs, f_gas=mg0 / M, d=d0, q=q0, qX=None, k=(10 ** -LB - 10 ** -LN) / 10 ** -LN, L_p0=LB, fit=fp,
                             judge=judge(fp), dlens=(10 ** -LN) * 1 / FC, lcdm_missing=1 - (10 ** -LN / FC) / 0.90)
SC["eFEDS 2e14 z0.35"] = EF["2e+14|0.35"]
if CHECKS: check("KA3b", abs(EF["2e+14|0.35"]["L_p0"] - 0.2818) <= 0.002, f"eFEDS pivot p = 0 with measured stars {EF['2e+14|0.35']['L_p0']:+.4f} vs SBC1 +0.2818")
POOL = ("CCCP", "CLASH", "SPT", "XXL", "ESH1", "eFEDS 2e14 z0.35")
P(f"{'scale':18s} {'n':>3s} {'f*':>5s} {'d_nl med':>8s} {'d_lens':>7s} {'q_sum':>6s} {'k_med':>5s} {'L(p=0)':>7s} {'p_hat':>13s}  H0 / H1")
for k in ("LoCuSS",) + POOL + ("X-COP",):
    o = SC[k]; f_ = o.get("fit"); ps = (f"{f_['p']:+.2f} +- {f_['s']:.2f}" if f_ and f_["p"] is not None and f_["s"] else (f"{f_['p']:+.2f} (no power)" if f_ and f_["p"] is not None else "n/a"))
    j = o.get("judge", {}); P(f"{k:18s} {o.get('n', 1):3d} {o.get('fstar_med', o.get('fstar', 0)):5.2f} {(o.get('dnl_med') or o.get('d') or float('nan')):8.3f} "
                              f"{(o.get('dlens_sum') or o.get('dlens') or float('nan')):7.3f} {(o.get('q_sum') or o.get('q')):6.2f} {(o.get('k_med') or o.get('k')):5.2f} "
                              f"{o['L_p0']:+7.3f} {ps:>13s}  {j.get('H0', '-')} / {j.get('H1', '-')}")
    if "halves" in o:
        for hn, hv in o["halves"].items():
            f_ = hv["fit"]; P(f"   {hn:15s} d_nl {hv['dnl_med']:.3f} q_sum {hv['q_sum']:.2f} p_hat " + (f"{f_['p']:+.2f} +- {f_['s']:.2f}" if f_["p"] is not None and f_["s"] else str(f_["p"])) + f"  {hv['judge']['H0']} / {hv['judge']['H1']}")
P("eFEDS relation bins (reported, not pooled):")
for kk, v in EF.items():
    f_ = v["fit"]; P(f"   {kk:12s} f_gas {v['f_gas']:.3f} f* {v['fstar']:.2f} d {v['d']:.3f} q {v['q']:.2f} p_hat " + (f"{f_['p']:+.2f} +- {f_['s']:.2f}" if f_["s"] else str(f_["p"])) + f"  LCDM missing {v['lcdm_missing']:+.2f}")
# pooled
pp = [(k, SC[k]["fit"]["p"], SC[k]["fit"]["s"]) for k in POOL if SC[k]["judge"]["power"]]
if pp:
    w = np.array([1 / s ** 2 for _, _, s in pp]); pv = np.array([p for _, p, _ in pp]); pm = float((w * pv).sum() / w.sum()); sm = float(w.sum() ** -0.5)
    chi2 = float((w * (pv - pm) ** 2).sum()); dof = len(pp) - 1
    from scipy.stats import chi2 as C2; pchi = float(C2.sf(chi2, dof)) if dof > 0 else 1.0
    maxsep = max((abs(a[1] - b[1]) / math.hypot(a[2], b[2]), a[0], b[0]) for a in pp for b in pp if a[0] < b[0]) if len(pp) > 1 else (0, "", "")
else: pm = sm = chi2 = pchi = None; dof = 0; maxsep = (0, "", "")
RES["pooled"] = dict(scales=[x[0] for x in pp], p=pm, s=sm, chi2=chi2, dof=dof, prob=pchi, maxsep=maxsep)
P(f"\nPOOLED (scales with power: {[x[0] for x in pp]}): p = {pm:+.3f} +- {sm:.3f}; chi2 {chi2:.2f} / {dof} (prob {pchi:.3g}); largest pairwise separation {maxsep[0]:.2f} sigma ({maxsep[1]} vs {maxsep[2]})")
# answer
pw = [SC[k]["judge"] for k in POOL if SC[k]["judge"]["power"]]
if pm is None: ans = "UNRESOLVED (no scale with power)"
elif (pchi is not None and pchi < 0.01) or maxsep[0] > 3: ans = "HS: NO SINGLE p (scale-dependent)"
elif all(j["H1"] == "consistent" for j in pw) and any(j["H0"] == "excluded" for j in pw) and abs(pm - 1) <= 2 * sm: ans = "H1: CHARGE ON THE COSMIC SHARE (p = 1)"
elif all(j["H0"] == "consistent" for j in pw) and abs(pm) <= 2 * sm: ans = "H0: RECORD HOLDS (p = 0)"
else: ans = "UNRESOLVED"
RES["answer"] = ans; P(f"ANSWER (frozen lines): {ans}")
# per-object chi2
P("\nPer-object chi2 (0.10 dex floor; sigma_i < 0.5): chi2(p=0) vs chi2(p=1)")
tot0 = tot1 = 0
for k in ("CCCP", "CLASH", "XXL", "ESH1", "SPT"):
    o = SC[k]; tot0 += o["chi2_p0"]; tot1 += o["chi2_p1"]; P(f"   {k:8s} n {o['n_chi2']:3d}: {o['chi2_p0']:7.1f} vs {o['chi2_p1']:7.1f}  (Delta {o['chi2_p0'] - o['chi2_p1']:+.1f})")
RES["perobj"] = dict(chi2_p0=tot0, chi2_p1=tot1); P(f"   total: {tot0:.1f} vs {tot1:.1f} (Delta {tot0 - tot1:+.1f})")
# h 0.686 cell (sum-level p) and identity p_lens
if CHECKS:
    P("\nh 0.686 cell (sum-level p_hat):")
    R6 = cag2_rows(h=0.686); h6 = {}
    for k in ("CCCP", "CLASH", "XXL", "ESH1"):
        R = R6[k]; ML, MN, MB = arr(R, "ML"), arr(R, "MN"), arr(R, "MB"); f_ = fit_p(ML, MN, MB - MN, arr(R, "dnl"), nb=500)
        h6[k] = f_; P(f"   {k:6s} p_hat {f_['p']:+.2f} +- {f_['s'] if f_['s'] else float('nan'):.2f}")
    RES["h0686"] = h6
    P("\nIDENTITY (reported only): p fitted against d_lens, any data")
    for k in ("LoCuSS", "CCCP", "CLASH", "XXL", "ESH1"):
        R = ROWS[k]; ML, MN, MB = arr(R, "ML"), arr(R, "MN"), arr(R, "MB"); ok = ML > 0
        f_ = fit_p(ML[ok], MN[ok], (MB - MN)[ok], (MN / (FC * np.where(ok, ML, 1)))[ok], nb=300)
        RES["identity"][k] = f_; P(f"   {k:6s} p_lens {f_['p'] if f_['p'] is not None else float('nan'):+.2f} (+- {f_['s'] if f_['s'] else float('nan'):.2f}); d_lens,S {SC[k]['dlens_sum']:.3f}")
# proxies
if CHECKS:
    P("\nPROXY screen: Spearman rho(log10 q_i, proxy), permutation p (5000, seed 29); q_i > 0 and sigma_i < 0.5")
    def perm_p(x, y, n=5000, seed=29):
        r0 = spearmanr(x, y).correlation; rng = np.random.default_rng(seed); c = 0
        for _ in range(n):
            if abs(spearmanr(x, rng.permutation(y)).correlation) >= abs(r0): c += 1
        return float(r0), (c + 1) / (n + 1)
    for k in ("LoCuSS", "CCCP", "CLASH", "XXL", "ESH1", "SPT"):
        R = [r for r in ROWS[k] if r["q"] > 0 and r["sig"] < 0.5]; RES["proxies"][k] = {}
        keys = sorted({kk for r in R for kk, v in r["prox"].items() if v is not None}) + (["dnl"] if k != "LoCuSS" else [])
        for px in keys:
            pr = [(math.log10(r["q"]), (r["dnl"] if px == "dnl" else r["prox"].get(px))) for r in R]
            pr = [(a, b) for a, b in pr if b is not None]
            if len(pr) < 8: continue
            rho, pv = perm_p(np.array([a for a, _ in pr]), np.array([b for _, b in pr]), n=2000)
            RES["proxies"][k][px] = dict(rho=rho, p=pv, n=len(pr)); P(f"   {k:6s} {px:8s} n {len(pr):3d} rho {rho:+.2f} p {pv:.4f}{'  TRACKS q' if pv < 0.01 else ''}")
# LCDM missing-baryon fractions
P("\nLCDM same rules: missing-baryon fraction m = 1 - d_lens,S / Y_b (Y_b 0.90 r500 / bands, 0.85 r2500); LCDM given the non-lensing total mass")
for k in ("LoCuSS", "CCCP", "CLASH", "XXL", "ESH1", "SPT"):
    o = SC[k]; yb = 0.85 if k == "CLASH" else 0.90; m = 1 - o["dlens_sum"] / yb
    RES["lcdm"][k] = dict(dlens=o["dlens_sum"], missing_vs_Yb=m, missing_raw=1 - o["dlens_sum"], L_total=o.get("lcdm_total"))
    P(f"   {k:6s} d_lens,S {o['dlens_sum']:.3f}: missing raw {1 - o['dlens_sum']:+.2f}, beyond Y_b {m:+.2f}; log10(sum M_lens / sum M_nl) " + (f"{o['lcdm_total']:+.3f}" if o.get("lcdm_total") is not None else "n/a"))
for kk in ("5e+13|0.35", "2e+14|0.35", "5e+14|0.35"):
    if kk in EF: RES["lcdm"]["eFEDS " + kk] = dict(dlens=EF[kk]["dlens"], missing_vs_Yb=EF[kk]["lcdm_missing"]); P(f"   eFEDS {kk}: d_lens {EF[kk]['dlens']:.3f}, missing beyond Y_b {EF[kk]['lcdm_missing']:+.2f} (b_WL calibrated: LCDM given M500 is 0 by construction)")
# galaxies (tabled)
ETA = (1 - 0.15712579897450307) / 0.15712579897450307 / 59.486123715
RES["galaxies"] = dict(eta_lagr_z0=ETA, Xsh_over_Xnat=59.486123715 / XNAT, ILC1_A_late=1.02, ILC1_A_early=1.75)
P(f"\nGalaxy branch (tabled): Xsh / X_nat = {59.486123715 / XNAT:.2f} = 1 / d_assumed with d_assumed {ETA:.4f}; ILC1 A late 1.02, early 1.75 -> q >= A")
RES["scales"] = SC; RES["eFEDS"] = EF
if MUT:
    base = json.load(open(os.path.join(HERE, "glc1_results.json")))
    d0 = base["perobj"]["chi2_p1"]; d1 = RES["perobj"]["chi2_p1"]
    RES["mutate"] = dict(chi2_p1_base=d0, chi2_p1_mut=d1, rise=d1 - d0, bites=bool(d1 - d0 >= 9))
    P(f"\nMUTATE: per-object chi2 of H1 {d0:.1f} -> {d1:.1f} (rise {d1 - d0:+.1f}): {'BITES' if d1 - d0 >= 9 else 'DOES NOT BITE'}")
def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items() if k not in ("Bd",)}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)): return o.item()
    if isinstance(o, np.ndarray): return clean(o.tolist())
    return o
RES["rows"] = {k: [{kk: vv for kk, vv in r.items() if kk != "Bd"} for r in v] for k, v in ROWS.items()}
RES["runtime_s"] = time.time() - T0; P(f"\nruntime {RES['runtime_s']:.0f} s")
json.dump(clean(RES), open(os.path.join(HERE, f"glc1_results{TAG}.json"), "w"), indent=1)
open(os.path.join(HERE, f"glc1{TAG}.out"), "w").write("\n".join(LOG) + "\n")

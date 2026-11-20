#!/usr/bin/env python3
"""GPC1 (FROZEN_CRITERIA.md): eRASS1 MGAS500 against deeper gas measurements at the same radius, in the ESH1 regime (CTS500 < 100).
Samples: D-eF eFEDS (Bahar+22), D-XXL XXL-100-GC (Eckert+16 gas), D-ACC (record F1 C3d stored ACCEPT ratios); KA on CAG2's bright
LoCuSS / CCCP matches. Question B: f_gas at M500_WL ~ 3.1e14 from WL-calibrated relations and eFEDS deep gas / Chiu+22 masses.
    python3 -I gpc1_compare.py <dir _external_data/gpc1> <dir _external_data/cag2> <dir with ACCEPT table1.tsv>          -> gpc1_compare.json, .out
    python3 -I gpc1_compare.py ... --mutate                                                                               -> *_MUTATE.*
kappa = 1/2 and X FITTED; cold dark energy is a gravitating field component, never a particle; not theory closed."""
import os, re, sys, json, math, importlib.util
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import numpy as np
from astropy.io import fits
from astropy.cosmology import FlatLambdaCDM
import astropy.units as u
GD, CD, AD = sys.argv[1], sys.argv[2], sys.argv[3]; MUT = "--mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); REPO = os.path.dirname(UP)
spec = importlib.util.spec_from_file_location("ocs1_formb", os.path.join(UP, "OCS1_independent_outer_cluster_shear", "ocs1_formb.py"))
F = importlib.util.module_from_spec(spec); spec.loader.exec_module(F); NS, RG = F.NS, F.RG
LOG = []
def P(s=""): print(s, flush=True); LOG.append(s)
COS = FlatLambdaCDM(H0=70, Om0=0.3)
E = fits.open(os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits"))[1].data
ERA, EDE, EZ = np.radians(E["RA"]), np.radians(E["DEC"]), np.asarray(E["BEST_Z"], float)
def gas_shape_M(R500):   # identical to CAG2 D1
    r = RG; rc = 0.15 * R500; sh = (1 + (r / rc) ** 2) ** (-1.0); sm = (1 + (R500 / rc) ** 2) ** (-1.0)
    sh = np.where(r > R500, sm * (r / R500) ** -NS["GC2_SLOPE"], sh); dm = 4 * np.pi * r ** 2 * sh
    return np.r_[0, np.cumsum(0.5 * (dm[1:] + dm[:-1]) * np.diff(r))]
def erass_at(j, r_mpc, mode="shape"):
    """eRASS1 MGAS500 (x 10^0.005, the chain's input) moved from its R500 to radius r_mpc; returns 1e14 M_sun."""
    R5e = E["R500"][j] / 1e3; m5 = E["MGAS500"][j] * 1e11 * 10 ** 0.005 / 1e14
    if mode == "pow1.3": return m5 * (r_mpc / R5e) ** 1.3
    Me = gas_shape_M(R5e); return m5 * float(np.interp(r_mpc, RG, Me) / np.interp(R5e, RG, Me))
def nearest(ra, de, z, rad, dz):
    a, d = math.radians(ra), math.radians(de)
    sep = np.degrees(np.arccos(np.clip(np.sin(d) * np.sin(EDE) + np.cos(d) * np.cos(EDE) * np.cos(ERA - a), -1, 1))) * 60
    sep = sep + 1e3 * (np.abs(EZ - z) > dz); j = int(np.argmin(sep))
    return (j, float(sep[j])) if sep[j] <= rad else (None, None)
def rd(f):
    L = [l.rstrip("\n").split("\t") for l in open(f) if not l.startswith("#") and l.strip()]
    h = L[0]; rows = [r for r in L[3:] if len(r) == len(h)]; return {k: [r[i].strip() for r in rows] for i, k in enumerate(h)}
def ecols(j): return dict(erass=str(E["NAME"][j]).strip(), CTS500=float(E["CTS500"][j]), M500cat=float(E["M500"][j]) / 10, z_e=float(EZ[j]),
                          EXT_LIKE=float(E["EXT_LIKE"][j]), EXP=float(E["EXP"][j]), R500e=float(E["R500"][j]) / 1e3)
OUT = dict(tag=TAG, checks={}, samples={})
# ------------------------------------------------------------------ build matched samples (one function so brackets can rebuild)
def build(rad_scale=1.0, dz=0.03, upper=False, mode="shape"):
    S = {}
    B = rd(os.path.join(GD, "bahar22_table2.tsv")); rows = []
    for i in range(len(B["ID"])):
        ul = B["l_Mgas500"][i] == "<"
        if (ul and not upper) or B["Mgas500"][i] == "": continue
        ra, de, z = float(B["RAJ2000"][i]), float(B["DEJ2000"][i]), float(B["z"][i])
        j, s = nearest(ra, de, z, 1.5 * rad_scale, dz)
        if j is None or not (E["MGAS500"][j] > 0): continue
        r_d = float(B["R500"][i]) * 60 * COS.kpc_proper_per_arcmin(z).to(u.kpc / u.arcsec).value / 1e3
        mg_d = float(B["Mgas500"][i]) * 1e12 / 1e14; mg_e = erass_at(j, r_d, mode)
        rows.append(dict(name=B["ID"][i], sep=s, z=z, r_deep=r_d, Mgas_deep=mg_d, Mgas_e=mg_e, upper=ul, Texp=float(B["Texp"][i]), **ecols(j)))
    S["D-eF"] = rows
    X = rd(os.path.join(GD, "xxl100gc.tsv")); rows = []
    for i in range(len(X["XLSSC"])):
        if X["Mgas500"][i] == "": continue
        ra, de, z = float(X["RAJ2000"][i]), float(X["DEJ2000"][i]), float(X["z"][i])
        j, s = nearest(ra, de, z, 2.0 * rad_scale, dz)
        if j is None or not (E["MGAS500"][j] > 0): continue
        r_d = float(X["r500MT"][i]); mg_d = float(X["Mgas500"][i]) * 1e13 / 1e14; mg_e = erass_at(j, r_d, mode)
        rows.append(dict(name="XLSSC " + X["XLSSC"][i], sep=s, z=z, r_deep=r_d, Mgas_deep=mg_d, Mgas_e=mg_e, upper=False, **ecols(j)))
    S["D-XXL"] = rows
    # D-ACC: F1 C3d stored same-shell ratios; re-match by F1's rule (3', |dz| <= 0.03) with ACCEPT table1 coordinates
    f1 = json.load(open(os.path.join(REPO, "rebuild_2026_10_22", "F1_cluster_cores", "f1_cluster_cores_results.json")))["C3d"]["accept"]
    def hms(s_): h_, m_, x_ = map(float, s_.split()); return 15 * (h_ + m_ / 60 + x_ / 3600)
    def dms(s_): s_ = s_.strip(); sg = -1 if s_.startswith("-") else 1; d_, m_, x_ = map(float, s_.lstrip("+-").split()); return sg * (d_ + m_ / 60 + x_ / 3600)
    T1 = {}
    for l in list(open(os.path.join(AD, "table1.tsv")))[3:]:
        p = l.rstrip("\n").split("\t")
        try: T1.setdefault(p[0].strip().upper().replace(" ", "_"), (hms(p[1]), dms(p[2]), float(p[3])))
        except Exception: pass
    rows = []
    for nm, rr, ratio in f1:
        if nm not in T1: continue
        ra, de, z = T1[nm]
        okm = (E["MGAS500"] > 0) & np.isfinite(E["MGAS500"]); a, d = math.radians(ra), math.radians(de)
        sep = np.degrees(np.arccos(np.clip(np.sin(d) * np.sin(EDE) + np.cos(d) * np.cos(EDE) * np.cos(ERA - a), -1, 1)))
        sep = np.where(okm, sep, 1e3); j = int(np.argmin(sep + 100 * (np.abs(EZ - z) > 0.03)))
        if sep[j] * 60 > 3 * rad_scale or abs(EZ[j] - z) > min(dz, 0.03): continue
        rows.append(dict(name=nm, sep=float(sep[j] * 60), z=z, r_over_R500=rr, ratio=ratio, upper=False, **ecols(j)))
    S["D-ACC"] = rows
    for k, rs in S.items():
        for r in rs: r["Delta"] = math.log10(r["ratio"]) if "ratio" in r else math.log10(r["Mgas_deep"] / r["Mgas_e"])
    return S
S = build()
# ------------------------------------------------------------------ MUTATE: permute deep gas within each sample
if MUT:
    rng = np.random.default_rng(7)
    for k, rs in S.items():
        d = np.array([r["Delta"] for r in rs]); base = np.array([(r["Mgas_deep"] if "Mgas_deep" in r else r["ratio"]) for r in rs])
        perm = rng.permutation(len(rs))
        for r, b in zip(rs, base[perm]):
            if "Mgas_deep" in r: r["Mgas_deep"] = b; r["Delta"] = math.log10(b / r["Mgas_e"])
            else: r["ratio"] = b; r["Delta"] = math.log10(b)
# ------------------------------------------------------------------ statistics
def boot_med(x, seed=19, nb=2000, fn=np.median):
    x = np.asarray(x, float); rng = np.random.default_rng(seed); idx = rng.integers(0, len(x), (nb, len(x)))
    return float(fn(x)), float(np.std([fn(x[i]) for i in idx]))
def sumratio(rs):
    a = [r for r in rs if "Mgas_deep" in r]; return math.log10(sum(r["Mgas_deep"] for r in a) / sum(r["Mgas_e"] for r in a)) if a else float("nan")
def summarise(S, low=100.0, use=("D-eF", "D-XXL", "D-ACC"), stat="median"):
    pool = [r for k in use for r in S[k] if r["CTS500"] < low]
    if stat == "median": v, s = boot_med([r["Delta"] for r in pool]) if len(pool) > 1 else (float("nan"), float("nan"))
    else:  # sum ratio over gas-mass samples, with D-ACC entering as median ratio x eRASS1 mass is not defined -> use only mass samples
        mp = [r for r in pool if "Mgas_deep" in r]; v = sumratio(mp)
        rng = np.random.default_rng(19); idx = rng.integers(0, len(mp), (2000, len(mp))); s = float(np.std([math.log10(sum(mp[i]["Mgas_deep"] for i in ii) / sum(mp[i]["Mgas_e"] for i in ii)) for ii in idx]))
    return dict(n=len(pool), v=v, s=s, Z=v / s if s > 0 else float("nan"))
def qa_word(st):
    if st["n"] < 10 or not (st["s"] <= 0.04): return "NO VERDICT"
    if st["v"] >= 0.05 and st["Z"] >= 3: return "GAS UNDERESTIMATED"
    if st["v"] < 0.05 and st["v"] + 2 * st["s"] < 0.10: return "GAS-POOR REAL"
    return "NO VERDICT"
def slope(rs, key, f=math.log10):
    x = np.array([f(r[key]) for r in rs]); y = np.array([r["Delta"] for r in rs]); b = np.polyfit(x, y, 1)
    rng = np.random.default_rng(13); bs = []
    for _ in range(2000):
        i = rng.integers(0, len(x), len(x))
        if np.ptp(x[i]) > 0: bs.append(np.polyfit(x[i], y[i], 1)[0])
    s = float(np.std(bs)); return dict(slope=float(b[0]), icpt=float(b[1]), s=s, Z=float(b[0] / s))
P(f"GPC1{(' ' + TAG) if TAG else ''}: eRASS1 MGAS500 vs deeper gas at the same radius; kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed")
for k, rs in S.items():
    d = np.array([r["Delta"] for r in rs]); lo = [r for r in rs if r["CTS500"] < 100]
    m, s = boot_med(d) if len(d) > 1 else (float("nan"), float("nan")); ml, sl = boot_med([r["Delta"] for r in lo]) if len(lo) > 1 else (float("nan"), float("nan"))
    o = dict(n=len(rs), n_low=len(lo), med=m, s=s, rms=float(np.std(d)), med_low=ml, s_low=sl, sumratio=sumratio(rs),
             cts_med=float(np.median([r["CTS500"] for r in rs])), M500_med=float(np.median([r["M500cat"] for r in rs])), z_med=float(np.median([r["z"] for r in rs])), rows=rs)
    OUT["samples"][k] = o
    P(f"{k}: n {len(rs)} (LOW {len(lo)}); median Delta {m:+.3f} +- {s:.3f}; LOW {ml:+.3f} +- {sl:.3f}; sum ratio {o['sumratio']:+.3f}; rms {o['rms']:.3f}; "
      f"median CTS500 {o['cts_med']:.0f}, M500cat {o['M500_med']:.2f}e14, z {o['z_med']:.2f}")
PR = summarise(S); W = qa_word(PR); OUT["primary"] = dict(PR, word=W)
P(f"\nPRIMARY pooled LOW (CTS500 < 100): n {PR['n']}, Delta_LOW {PR['v']:+.3f} +- {PR['s']:.3f} (Z {PR['Z']:+.1f}); upper 2 sigma {PR['v'] + 2 * PR['s']:+.3f} -> question A word: {W}")
allp = [r for k in S for r in S[k]]
TR = {k: slope(allp, k, f) for k, f in (("CTS500", math.log10), ("M500cat", math.log10), ("z", float), ("EXT_LIKE", math.log10))}
OUT["trends"] = TR
for k, t in TR.items(): P(f"  trend Delta vs {k}: slope {t['slope']:+.3f} +- {t['s']:.3f} (Z {t['Z']:+.1f}){' CALLED' if abs(t['Z']) > 3 else ''}")
corr = PR["v"]; corr_s = PR["s"]
if abs(TR["CTS500"]["Z"]) > 3:
    t = TR["CTS500"]; pred = t["icpt"] + t["slope"] * math.log10(51); P(f"  counts trend CALLED: prediction at CTS500 51 = {pred:+.3f}")
    OUT["trend_pred_51"] = pred; corr = pred
    if pred >= 0.05 and t["Z"] >= 3: W = "GAS UNDERESTIMATED"; OUT["primary"]["word"] = W
OUT["correction"] = dict(v=corr, s=corr_s)
# ------------------------------------------------------------------ brackets (FRAGILE)
if not MUT:
    BR = {}
    def br(name, st): BR[name] = dict(st, word=qa_word(st)); P(f"  bracket {name:34s}: n {st['n']}, {st['v']:+.3f} +- {st['s']:.3f} -> {BR[name]['word']}")
    P("\nbrackets:")
    br("match 1.0' |dz|<=0.02", summarise(build(rad_scale=1 / 1.5, dz=0.02)))
    br("deep upper limits at limit", summarise(build(upper=True)))
    br("aperture M_gas ~ r^1.3", summarise(build(mode="pow1.3")))
    br("sum ratio (mass samples)", summarise(S, stat="sum"))
    br("D-eF alone", summarise(S, use=("D-eF",)))
    br("drop D-ACC", summarise(S, use=("D-eF", "D-XXL")))
    br("LOW = CTS500 < 60", summarise(S, low=60))
    OUT["brackets"] = BR; FR = [k for k, b in BR.items() if b["word"] != W]
    OUT["fragile"] = FR; P(f"FRAGILE flips: {FR if FR else 'none'}")
# ------------------------------------------------------------------ checks (central run only)
if not MUT:
    # KA1: CAG2 D1 on the bright clusters with this lane's matching / moving code
    SM = json.load(open(os.path.join(UP, "CAG2_per_cluster_lensing_amplitude", "cag2_samples.json"))); co = {}
    for ln in open(os.path.join(CD, "src_1901.11276", "sr_sample_table.tex")):
        p = [x.strip() for x in ln.replace("\\\\", "").split("&")]
        if len(p) == 7 and re.match(r"^-?\d", p[1]): co[("S1", p[0])] = (float(p[1]), float(p[2]))
    def sexa(ra, de):
        h, m, s = [float(x) for x in ra.split(":")]; sg = -1 if de.strip().startswith("-") else 1; d, dm, ds = [abs(float(x)) for x in de.split(":")]
        return 15 * (h + m / 60 + s / 3600), sg * (d + dm / 60 + ds / 3600)
    for ln in open(os.path.join(CD, "src_1210.3689", "table1.tex")):
        p = [x.strip() for x in ln.replace("\\\\", "").split("&")]
        if len(p) >= 10 and ":" in p[1]: co[("S2", p[0])] = sexa(p[1], p[2])
    G = 6.674e-11; MPC = 3.0857e22
    def rho_c(z, Om=0.3, h=0.7):
        H = 100e3 * h / MPC * math.sqrt(Om * (1 + z) ** 3 + 1 - Om); return 3 * H ** 2 / (8 * math.pi * G) * MPC ** 3 / F.MSUN
    ka = {}; KAR = {}
    for sn, want in (("S1", 0.015), ("S2", -0.007)):
        dl = []; rows = []
        for c in SM[sn]:
            if (sn, c["name"]) not in co: continue
            ra, de = co[(sn, c["name"])]; j, s = nearest(ra, de, c["z"], 3.0, 0.02)
            if j is None or not (E["MGAS500"][j] > 0): continue
            r5 = c.get("r500") or (3 * c["M_lens"] * 1e14 / (4 * math.pi * 500 * rho_c(c["z"]))) ** (1 / 3)
            dd = math.log10(c["Mgas"] / erass_at(j, r5)); dl.append(dd); rows.append(dict(name=c["name"], CTS500=float(E["CTS500"][j]), M500cat=float(E["M500"][j]) / 10, z=c["z"], Delta=dd))
        ka[sn] = (float(np.median(dl)), want, len(dl)); KAR[sn] = rows
    ok1 = all(abs(a - b) <= 0.005 for a, b, _ in ka.values())
    P(f"\nKA1 CAG2 D1 reproduced: S1 {ka['S1'][0]:+.4f} (n {ka['S1'][2]}) vs +0.015; S2 {ka['S2'][0]:+.4f} (n {ka['S2'][2]}) vs -0.007 -> {'PASS' if ok1 else 'FAIL'}")
    ef = S["D-eF"]; rr = np.median([r["r_deep"] / r["R500e"] for r in ef]); mr = np.median([r["Mgas_deep"] / r["Mgas_e"] for r in ef])
    ok2 = 0.75 <= rr <= 1.33 and 0.3 <= mr <= 3
    P(f"KA2 units: median R500_eFEDS / R500_eRASS1 {rr:.3f}; median gas ratio {mr:.3f} -> {'PASS' if ok2 else 'FAIL'}")
    ok3 = len(S["D-ACC"]) >= 45; P(f"KA3 ACCEPT names re-matched: {len(S['D-ACC'])} of 51 -> {'PASS' if ok3 else 'FAIL'}")
    OUT["checks"] = dict(KA1=dict(ok=ok1, vals=ka), KA2=dict(ok=bool(ok2), r_ratio=float(rr), m_ratio=float(mr)), KA3=dict(ok=ok3, n=len(S["D-ACC"])))
    # bright KA clusters added to the trend fit (reported only, A1 not needed: no word depends on it)
    allb = allp + [dict(r, EXT_LIKE=1.0) for sn in KAR for r in KAR[sn]]
    tb = slope(allb, "CTS500"); OUT["trend_with_bright"] = tb
    P(f"  (reported) trend Delta vs CTS500 including the 32 bright KA matches: slope {tb['slope']:+.3f} +- {tb['s']:.3f} (Z {tb['Z']:+.1f})")
    # ------------------------------------------------------------------ question B
    z0, M0 = 0.28, 3.1e14; Ez = math.sqrt(0.3 * (1 + z0) ** 3 + 0.7)
    fA = math.exp(1.95 + 1.29 * math.log(M0 * Ez / 1e14)) * 1e12 / Ez / M0
    fC = 5.69e13 * (M0 / 4.8e14) ** 1.33 * ((1 + z0) / 1.6) ** -0.15 / M0
    fE = 0.055 * (M0 / 1e14) ** 0.21
    fM = 0.97e14 / Ez * (M0 * Ez / 7.41e14) ** 0.77 / M0
    CH = rd(os.path.join(GD, "chiu22_tablec1.tsv")); cm = {n.lstrip("J"): float(m) for n, m in zip(CH["Name"], CH["logM500R0.2B"]) if m}
    B = rd(os.path.join(GD, "bahar22_table2.tsv")); fe = []
    for i in range(len(B["ID"])):
        if B["l_Mgas500"][i] == "<" or B["Mgas500"][i] == "" or B["ID"][i] not in cm: continue
        M = 10 ** cm[B["ID"][i]] / 0.7
        if 2e14 <= M <= 5e14: fe.append(float(B["Mgas500"][i]) * 1e12 / M)
    feM, feS = boot_med(fe) if len(fe) > 1 else (float("nan"), float("nan"))
    lit = dict(Akino22=fA, Chiu18=fC, Eckert16=fE, eFEDS_deep_over_Chiu22=feM)
    D = {k: math.log10(v / 0.082) for k, v in lit.items()}; Dm = float(np.median(list(D.values())))
    qb = "NORMAL" if Dm <= 0.10 else ("BELOW LITERATURE" if Dm >= 0.15 else "AMBIGUOUS")
    OUT["qB"] = dict(f=lit, D=D, D_median=Dm, word=qb, Mulroy19_extrap=fM, eFEDS_n=len(fe), eFEDS_s=feS)
    P("\nquestion B: f_gas at M500_WL 3.1e14, z 0.28, against ESH1's 0.082")
    for k in lit: P(f"   {k:24s} f_gas {lit[k]:.4f}  D {D[k]:+.3f}" + (f"  (n {len(fe)}, +- {feS:.4f})" if k.startswith("eFEDS") else ""))
    P(f"   Mulroy19 (extrapolated, bracket) f_gas {fM:.4f}  D {math.log10(fM / 0.082):+.3f}")
    P(f"   median D {Dm:+.3f} -> {qb}")
json.dump(OUT, open(os.path.join(HERE, f"gpc1_compare{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"gpc1_compare{TAG}.out"), "w").write("\n".join(LOG) + "\n")

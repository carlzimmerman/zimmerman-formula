"""BHR1: form B's black-hole relations, derived and tested on disk data.

Criteria: FROZEN_CRITERIA.md (committed alone first). Usage:
  python3 bhr1.py            -> bhr1.json / bhr1.out
  python3 bhr1.py --mutate   -> bhr1_MUTATE.json / bhr1_MUTATE.out (exit 1 if a mutation does not bite)
No network. Reads only files under the repository.
"""
import json, re, sys, math
from pathlib import Path
import numpy as np
from bs4 import BeautifulSoup

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
HC = ROOT / "horizon_cluster_2026_11_05" / "data"
MUT = "--mutate" in sys.argv
OUT = {}
LINES = []
def say(*a):
    s = " ".join(str(x) for x in a); LINES.append(s); print(s)

# ---------------- constants (frozen) ----------------
G = 6.674e-11; c = 2.99792458e8; Msun = 1.989e30; hbar = 1.0546e-34; kB = 1.3807e-23
pc = 3.0857e16; kpc = 1e3 * pc; Mpc = 1e6 * pc; yr = 3.15576e7; Gyr = 1e9 * yr
kes = 0.0346; eps = 0.1; sigT = 6.6524587e-29; mp = 1.67262e-27
H0 = 67.40e3 / Mpc; OL = 0.6847; X = 5.41; Ob = 0.04924; Om = (1 + X) * Ob
kappa = 0.5
rho_crit = 3 * H0**2 / (8 * math.pi * G)
A0 = {"canonical": kappa * c * math.sqrt(G * OL * rho_crit), "alt": kappa * c * math.sqrt(G * rho_crit)}
Lstar = 25 * pc
t_Edd = sigT * c / (4 * math.pi * G * mp); t_Sal = eps / (1 - eps) * t_Edd
SEED = 20261210; NB = 2000

def nu(y): return 0.5 + np.sqrt(0.25 + 1.0 / y)

# ---------------- data ----------------
def key(t): return re.sub(r"^N(GC)?0*", "N", re.sub(r"\s+", "", t))
def num(s):
    m = re.match(r"\s*([-+−]?\d+\.?\d*)", s.replace("−", "-"))
    return float(m.group(1)) if m else None

ul = {key(r["name"]) for r in json.load(open(HC / "bh_upper_limit_audit.json"))["rows"]}
soup = BeautifulSoup(open(HC / "vandenbosch_source.html", encoding="utf-8").read(), "html.parser")
vdb = []
for tr in soup.find("table", id="Sx1.T2.2").find_all("tr"):
    cs = [td.get_text(" ", strip=True) for td in tr.find_all("td")]
    if len(cs) < 11 or not cs[0]: continue
    D, lm, ls, lre = num(cs[1]), num(cs[2]), num(cs[3]), num(cs[5])
    if None in (D, lm, ls): continue
    am = re.match(r"\s*([-\d.]+)\s*[−-]\s*([\d.]+)\s*\+", cs[2].replace("−", "-"))
    vul = bool(am) and float(am.group(2)) >= float(am.group(1)) - 1e-9   # vdB's own upper limit (lower error = value)
    vdb.append({"name": cs[0], "key": key(cs[0]), "logM": lm, "logsig": ls, "logRe": lre, "method": cs[9], "vdb_ul": vul})
vdb_clean = [r for r in vdb if r["key"] not in ul and not r["vdb_ul"]]
vdb_ownul = [r for r in vdb if not r["vdb_ul"]]  # variant: keeps the 16 audit entries
gas = json.load(open(HC / "gaspari.json"))["optical_table"]
gas_clean = [r for r in gas if r["name"] not in ul and not r["limit_logMBH"] and r["logSigma"] is not None]
dav = json.load(open(HC / "davis.json"))["rows"]
gal = json.load(open(HC / "galaxies.json"))["rows"]
gal_clean = [r for r in gal if not r["author_excluded"] and not r["upper_limit"] and r["logMsph"] is not None and r["logMgal"] is not None]
say(f"DATA vdB rows {len(vdb)}; own upper limits {sum(r['vdb_ul'] for r in vdb)}; audit UL matched {sum(r['key'] in ul for r in vdb)}; clean {len(vdb_clean)}; "
    f"Gaspari optical clean {len(gas_clean)}; Davis {len(dav)}; galaxies.json clean {len(gal_clean)}")
OUT["data_counts"] = {"vdb": len(vdb), "vdb_clean": len(vdb_clean), "gaspari_clean": len(gas_clean),
                      "davis": len(dav), "galaxies_clean": len(gal_clean)}

# ---------------- fitting ----------------
rng = np.random.default_rng(SEED)
def ols(X_, y):
    A = np.column_stack([np.ones(len(y))] + list(X_))
    b, *_ = np.linalg.lstsq(A, y, rcond=None)
    return b, float(np.std(y - A @ b, ddof=A.shape[1]))
def boot(X_, y, idx):
    est = []
    n = len(y)
    for _ in range(NB):
        k = rng.integers(0, n, n)
        b, _ = ols([x[k] for x in X_], y[k]); est.append(b[idx])
    est = np.array(est)
    return {"q025": float(np.percentile(est, 2.5)), "q16": float(np.percentile(est, 16)),
            "q84": float(np.percentile(est, 84)), "q975": float(np.percentile(est, 97.5))}
def word(pred, val, ci):
    if ci["q025"] <= pred <= ci["q975"]: return "CONSISTENT"
    hw = (ci["q84"] - ci["q16"]) / 2
    return "TENSION" if abs(pred - val) < 3 * hw else "INCONSISTENT"
def bisector(x, y):
    b1 = np.polyfit(x, y, 1)[0]; b2 = 1 / np.polyfit(y, x, 1)[0]
    return float((b1 * b2 - 1 + math.sqrt((1 + b1**2) * (1 + b2**2))) / (b1 + b2))
def slope_test(x, y, pred, label):
    b, s = ols([x], y); ci = boot([x], y, 1)
    w = word(pred, b[1], ci)
    r = {"N": len(y), "slope": float(b[1]), "intercept": float(b[0]), "scatter": s, "ci": ci,
         "bisector_slope": bisector(x, y), "pred": pred, "word": w}
    say(f"  {label}: N {len(y)} slope {b[1]:.3f} [95% {ci['q025']:.2f}, {ci['q975']:.2f}] bisector "
        f"{r['bisector_slope']:.2f} scatter {s:.3f} | pred {pred} -> {w}")
    return r

# ================= R1 King in form B =================
say("\nR1 M_BH-sigma (King momentum balance in form B's law)")
def M_sigma(sig, fg, kes_=kes): return fg * kes_ * sig**4 / (math.pi * G**2)
def W_ratio(R, sig, a0):  # W_B / W_King = g/(a0+g), g = 2 sig^2/R
    g = 2 * sig**2 / R; return g / (a0 + g)
fg_rule5 = 1 / (1 + X); fg_law = 1.0
if MUT: fg_rule5 *= 10; fg_law *= 10   # M2
pred_norm = {"rule5": math.log10(M_sigma(2e5, fg_rule5) / Msun), "law": math.log10(M_sigma(2e5, fg_law) / Msun)}
say(f"  predicted log M at 200 km/s: rule5 (f_g {fg_rule5:.3f}) {pred_norm['rule5']:.3f}; law (f_g {fg_law}) {pred_norm['law']:.3f}")
OUT["R1_pred_logM200"] = pred_norm
R1 = {}
for lab, rows, f in [("vdB", vdb_clean, lambda r: (r["logsig"], r["logM"])),
                     ("Gaspari", gas_clean, lambda r: (r["logSigma"], r["logMBH"]))]:
    xs = np.array([f(r)[0] for r in rows]) - math.log10(200); ys = np.array([f(r)[1] for r in rows])
    st = slope_test(xs, ys, 4.0, f"{lab} slope")
    # normalisation at slope fixed to 4: intercept = mean(y - 4x); population interval = scatter
    resid = ys - 4 * xs; a = float(np.mean(resid)); s = float(np.std(resid, ddof=1))
    bs = [np.mean(resid[rng.integers(0, len(resid), len(resid))]) for _ in range(NB)]
    hw68 = math.sqrt(((np.percentile(bs, 84) - np.percentile(bs, 16)) / 2)**2 + s**2)
    norm = {}
    for rd in ("rule5", "law"):
        d = pred_norm[rd] - a
        norm[rd] = {"pred": pred_norm[rd], "fit_at_slope4": a, "pop_halfwidth68": hw68, "offset": d,
                    "word": "CONSISTENT" if abs(d) <= 1.96 * hw68 else ("TENSION" if abs(d) < 3 * hw68 else "INCONSISTENT")}
        say(f"  {lab} normalisation (slope 4): fit {a:.3f} +- {hw68:.3f} (pop) | {rd} pred {pred_norm[rd]:.3f} -> {norm[rd]['word']}")
    st["norm"] = norm; R1[lab] = st
# variant: vdB with upper limits kept
xs = np.array([r["logsig"] for r in vdb_ownul]) - math.log10(200); ys = np.array([r["logM"] for r in vdb_ownul])
R1["vdB_with_UL_variant"] = slope_test(xs, ys, 4.0, "vdB incl. 16 audit UL (variant)")
OUT["R1"] = R1

say("\nR1-low-sigma: log M = a + b log(sig/200) + c log10(1 + a0 R_e/(2 sig^2)); form B pred c = -1, LCDM c = 0")
rows = [r for r in vdb_clean if r["logRe"] is not None]
sig = 10**np.array([r["logsig"] for r in rows]) * 1e3; Re = 10**np.array([r["logRe"] for r in rows]) * kpc
ys = np.array([r["logM"] for r in rows]); xs = np.log10(sig / 2e5)
R1L = {}
for fo, a0 in A0.items():
    x = a0 * Re / (2 * sig**2)
    if MUT: x = -a0 * Re / (2 * sig**2) * 0.5  # M1: law sign flip changes the regressor (1 - x form)
    L = np.log10(1 + x)
    b, s = ols([xs, L], ys); ci = boot([xs, L], ys, 2)
    w = word(-1.0, b[2], ci); excl0 = not (ci["q025"] <= 0 <= ci["q975"])
    R1L[fo] = {"N": len(ys), "b": float(b[1]), "c": float(b[2]), "ci_c": ci, "word_vs_minus1": w,
               "zero_excluded": excl0, "x_range": [float(x.min()), float(np.median(x)), float(x.max())],
               "lever_dex": float(L.max() - L.min())}
    say(f"  {fo}: N {len(ys)} x min/med/max {x.min():.3f}/{np.median(x):.3f}/{x.max():.3f} (lever {L.max()-L.min():.3f} dex); "
        f"c {b[2]:.2f} [95% {ci['q025']:.2f}, {ci['q975']:.2f}] -> vs -1 {w}; c = 0 excluded: {excl0}")
OUT["R1_low_sigma"] = R1L

# ================= R2 fixed baryon fraction, deep regime =================
say("\nR2 fixed baryon fraction (deep regime): slopes 4 (V_f), 1 (M_b); a0 cross-check")
R2 = {}
dv = [r for r in dav if r["vmax_km_s"] and not r["limit_vmax"]]
R2["M_Vf_Davis"] = slope_test(np.log10([r["vmax_km_s"] / 200 for r in dv]), np.array([r["logMBH"] for r in dv]), 4.0, "Davis M_BH-v_max")
R2["M_Msph"] = slope_test(np.array([r["logMsph"] - 11 for r in gal_clean]), np.array([r["logMBH"] for r in gal_clean]), 1.0, "M_BH-M_sph (galaxies.json)")
R2["M_Mgal_variant"] = slope_test(np.array([r["logMgal"] - 11 for r in gal_clean]), np.array([r["logMBH"] for r in gal_clean]), 1.0, "M_BH-M_gal (variant)")
gb = [r for r in gas_clean if r["logMbulge"] is not None]
a0est = (81 / 4) * (10**np.array([r["logSigma"] for r in gb]) * 1e3)**4 / (G * 10**np.array([r["logMbulge"] for r in gb]) * Msun)
R2["a0_crosscheck"] = {}
for fo, a0 in A0.items():
    m = float(np.median(a0est / a0))
    R2["a0_crosscheck"][fo] = {"N": len(gb), "median_a0est_over_a0": m, "p16": float(np.percentile(a0est / a0, 16)),
                               "p84": float(np.percentile(a0est / a0, 84)), "deep_applies": (1 / 3 <= m <= 3)}
    say(f"  a0 cross-check {fo}: N {len(gb)} median a0_est/a0 {m:.1f} (16-84 {np.percentile(a0est/a0,16):.1f}-{np.percentile(a0est/a0,84):.1f}) -> deep reading applies to bulges: {1/3<=m<=3}")
OUT["R2"] = R2

# ================= R3 sphere of influence =================
say("\nR3 sphere of influence vs r_M: Q = sig^4/(G M a0) = (r_M/r_infl)^2")
sig = 10**np.array([r["logsig"] for r in vdb_clean]) * 1e3; M = 10**np.array([r["logM"] for r in vdb_clean]) * Msun
rinf = G * M / sig**2
R3 = {}
for fo, a0 in A0.items():
    a0u = a0 * (100 if MUT else 1)  # M4
    Q = sig**4 / (G * M * a0u); n1 = int((Q < 1).sum())
    const = fg_rule5 * kes * a0u / (math.pi * G)  # (r_infl/r_M)^2 on M_sigma rule5
    i = int(np.argmin(Q))
    R3[fo] = {"min_Q": float(Q.min()), "min_name": vdb_clean[i]["name"], "median_Q": float(np.median(Q)), "n_Q_lt_1": n1,
              "n_rinfl_gt_Lstar": int((rinf > Lstar).sum()), "N": len(Q), "Q_on_Msigma_rule5": 1 / const,
              "word": "CONSISTENT" if n1 == 0 else ("TENSION" if n1 <= 2 else "INCONSISTENT")}
    say(f"  {fo}: N {len(Q)} Q min {Q.min():.1f} ({vdb_clean[i]['name']}) median {np.median(Q):.0f}; Q<1: {n1}; "
        f"r_infl > L*: {(rinf>Lstar).sum()}; on M_sigma(rule5) Q = {1/const:.0f} -> {R3[fo]['word']}")
OUT["R3"] = R3

# ================= R4 early SMBH =================
say("\nR4 early SMBHs: Eddington budget on form B's background (Omega_m = (1+X) Omega_b)")
def age(z, Om_=Om):
    OL_ = 1 - Om_
    # flat matter + Lambda, exact
    return 2 / (3 * H0 * math.sqrt(OL_)) * math.asinh(math.sqrt(OL_ / Om_) * (1 + z)**-1.5)
say(f"  Omega_m {Om:.4f}; t0 {age(0)/Gyr:.3f} Gyr; t_Edd {t_Edd/1e6/yr:.1f} Myr, t_Sal {t_Sal/1e6/yr:.1f} Myr")
objs = {"A2744-QSO1": (7.0451, 10**7.7), "GN-z11": (10.6, 1e6)}
R4 = {"t0_Gyr": age(0) / Gyr, "t_Sal_Myr": t_Sal / 1e6 / yr, "objects": {}}
for nm, (z, Mo) in objs.items():
    d = {}
    for zs in (20, 25):
        ef = (age(z) - age(zs)) / t_Sal; ms = Mo * math.exp(-ef)
        d[f"zseed{zs}"] = {"efolds": ef, "Mseed_min": ms}
    ms25 = d["zseed25"]["Mseed_min"]
    d["word"] = "CONSISTENT" if ms25 <= 1e5 else ("TENSION" if ms25 <= 1e6 else "INCONSISTENT")
    if nm == "A2744-QSO1":
        d["Mseed_min_pm0p3dex_z25"] = [ms25 * 10**-0.3, ms25 * 10**0.3]
    R4["objects"][nm] = d
    say(f"  {nm} z {z} M {Mo:.2e}: seed z20 {d['zseed20']['efolds']:.2f} e-folds -> M_seed >= {d['zseed20']['Mseed_min']:.2e}; "
        f"z25 {d['zseed25']['efolds']:.2f} -> {ms25:.2e} -> {d['word']}")
# LCDM comparison: Planck-like Omega_m 0.3153 (same H0)
R4["LCDM_age_diff_QSO1_Myr"] = (age(7.0451, 0.3153) - age(7.0451)) / 1e6 / yr
say(f"  LCDM (Omega_m 0.3153) vs form B age at z 7.05 differ by {R4['LCDM_age_diff_QSO1_Myr']:.2f} Myr")
# law boost bound on seed halos
bb = {}
for Mh in (1e6, 1e7, 1e8):
    for zs in (20, 25):
        rc = rho_crit * (Om * (1 + zs)**3 + 1 - Om)
        R = (3 * Mh * Msun / (4 * math.pi * 200 * rc))**(1 / 3); g = G * Mh * Msun / R**2
        row = {}
        for fo, a0 in A0.items():
            y = g / a0; n = float(nu(y))
            rho_ta = 5.55 * Om * rho_crit * (1 + zs)**3
            tff = math.sqrt(3 * math.pi / (32 * G * rho_ta)); gain = tff * (1 - n**-0.5) / t_Sal
            row[fo] = {"g_over_a0": y, "nu": n, "efold_gain_max": gain}
        bb[f"M{Mh:.0e}_z{zs}"] = row
mx = max(v[fo]["efold_gain_max"] for v in bb.values() for fo in A0)
R4["law_boost_bound"] = bb; R4["max_efold_gain"] = mx
say(f"  law boost on seed halos (if read as slow systems): max e-fold gain {mx:.3f} (both footings, 1e6-1e8 at z 20-25)")
say("  UHZ1: DERIVED ONLY (no numbers on disk); M_seed,min = M_obs exp(-(t(10.07) - t(z_seed))/t_Sal), "
    f"z_seed 25 factor exp(-{(age(10.07)-age(25))/t_Sal:.2f})")
R4["UHZ1_factor_z25"] = math.exp(-(age(10.07) - age(25)) / t_Sal)
OUT["R4"] = R4

# ================= R5 GW =================
say("\nR5 GW speed, dipole, PTA band")
c13 = 0.0; cT = 1 / math.sqrt(1 - c13)
muK = math.sqrt(2 * 7e-12) / (10 * kpc)
c14_ligo = 2 * (muK / (2 * math.pi / (c / 100.0)))**2; c14_pta = 2 * (muK / (2 * math.pi / (c / 1e-8)))**2
pta = {}
for Mb in (1e8, 1e9, 1e10):
    for r in (0.01, 0.1, 1, 10):
        g = G * Mb * Msun / (r * pc)**2
        pta[f"M{Mb:.0e}_r{r}pc"] = {fo: {"g_over_a0": g / a0, "nu_minus_1": float(nu(g / a0) - 1)} for fo, a0 in A0.items()}
numax = max(v[fo]["nu_minus_1"] for v in pta.values() for fo in A0)
# at 10 pc the host's stars add; the BH-only value is an upper bound on nu - 1
R5 = {"cT_minus_1": cT - 1, "GW170817": "CONSISTENT" if abs(cT - 1) < 3e-15 else "INCONSISTENT",
      "muK_per_m": muK, "c14_eff_LIGO": c14_ligo, "c14_eff_PTA": c14_pta, "pta": pta, "max_nu_minus_1": numax}
say(f"  c_T - 1 = {cT-1:.1e} -> {R5['GW170817']}; mu_K {muK:.2e} /m; c14_eff LIGO {c14_ligo:.1e}, PTA {c14_pta:.1e}")
say(f"  PTA band (BH-only field, 0.01-10 pc, 1e8-1e10 Msun): max nu - 1 = {numax:.2e} (pred < 1e-3: {numax < 1e-3})")
OUT["R5"] = R5

# ================= R6 charge =================
say("\nR6 charge budget (brackets)")
Mb = 1e9 * Msun; s = 2e5; rI = G * Mb / s**2; rho_iso = s**2 / (2 * math.pi * G * rI**2)
rho_cold = X * rho_iso  # generous: field at share X at r_infl
dM_coll = rho_cold * 16 * math.pi * (G * Mb)**2 / (c**2 * s) * 13.8 * Gyr
X_BHL = X * (1e4 / s)**3
R6 = {"r_infl_pc": rI / pc, "dMcold_collisionless_over_M": dM_coll / Mb, "X_BH_BHL_upper": X_BHL,
      "core_shift_BCG": 1e10 / 1e13}
say(f"  1e9 Msun hole, sigma 200: collisionless capture over 13.8 Gyr at share-X density {dM_coll/Mb:.1e} of M_BH; "
    f"BHL upper X_BH {X_BHL:.1e} (vs X 5.41); BCG core charge/baryon shift ~ {1e10/1e13:.0e}")
OUT["R6"] = R6

# ================= R7 Hawking / horizon =================
say("\nR7 T_H at a0 vs de Sitter")
R7 = {}
for fo, a0 in A0.items():
    Ma0 = c**4 / (4 * G * a0); TU = hbar * a0 / (2 * math.pi * c * kB)
    TH = hbar * (c**4 / (4 * G * Ma0)) / (2 * math.pi * c * kB)
    Href = H0 * math.sqrt(OL) if fo == "canonical" else H0
    TdS = hbar * Href / (2 * math.pi * kB)
    R7[fo] = {"M_a0_Msun": Ma0 / Msun, "T_H_K": TH, "T_U_K": TU, "T_dS_Href_K": TdS, "ratio_dS_over_U": TdS / TU,
              "cH0_over_a0": c * H0 / a0, "rs_over_c_over_H0": (2 * G * Ma0 / c**2) / (c / H0)}
    say(f"  {fo}: a0 {a0:.4e}; M_a0 {Ma0/Msun:.3e} Msun; T_H {TH:.3e} K = T_U {TU:.3e}; T_dS(H_ref)/T_U {TdS/TU:.4f}; "
        f"cH0/a0 {c*H0/a0:.3f}")
pred_ratio = 1 / (kappa * math.sqrt(3 / (8 * math.pi)))
S = set()
for p in range(1, 10):
    for q in range(1, 10):
        for m in (-1, 0, 1):
            for n in (1, 2, 3, 5, 6):
                v = p / q * math.pi**m * math.sqrt(n)
                if 0.5 < v < 40: S.add(round(v, 12))
grid = np.exp(np.linspace(0, math.log(20), 200001)); Sa = np.array(sorted(S))
hit = np.zeros_like(grid, bool)
for v in Sa: hit |= np.abs(grid / v - 1) <= 0.05
pLEE = float(hit.mean())
targets = {"ratio_5.79": pred_ratio, "cH0/a0_canonical": R7["canonical"]["cH0_over_a0"], "cH0/a0_alt": R7["alt"]["cH0_over_a0"]}
R7["ratio_predicted"] = pred_ratio; R7["LEE"] = {"set_size": len(Sa), "p_random_match": pLEE,
    "nearest": {k: float(Sa[np.argmin(np.abs(np.log(Sa / v)))]) for k, v in targets.items()},
    "word": "NUMEROLOGY" if pLEE > 0.05 else "not numerology-level"}
say(f"  rewriting: T_dS/T_U = 1/(kappa sqrt(3/8pi)) = {pred_ratio:.4f}; LEE set {len(Sa)} constants cover "
    f"{pLEE*100:.1f} % of log[1,20] at +-5 % -> {R7['LEE']['word']}; 2 pi off by {(2*math.pi/pred_ratio-1)*100:.1f} %")
OUT["R7"] = R7

# ================= controls =================
say("\nControls")
K = {}
K["K0_W_a0_to_0"] = abs(W_ratio(1 * kpc, 2e5, 0.0) - 1) < 1e-15
K["K0_textbook_Msigma_logM200"] = math.log10(M_sigma(2e5, Ob / Om) / Msun)
K["K0_t0_within_1pc"] = abs(age(0) / Gyr - 13.8) / 13.8 < 0.01
xs0 = np.array([r["logsig"] for r in vdb_clean]) - math.log10(200)
k1 = {}
for planted in (4.0, 5.0):
    yy = 8.5 + planted * xs0 + rng.normal(0, 0.4, len(xs0)); b, _ = ols([xs0], yy); ci = boot([xs0], yy, 1)
    k1[str(planted)] = {"slope": float(b[1]), "ci": ci, "recovered": ci["q025"] <= planted <= ci["q975"]}
K["K1"] = k1
# M3 planted c = -1 recovered (vdB x, canonical)
rows_ = [r for r in vdb_clean if r["logRe"] is not None]
sg = 10**np.array([r["logsig"] for r in rows_]) * 1e3; RR = 10**np.array([r["logRe"] for r in rows_]) * kpc
xs_ = np.log10(sg / 2e5); L_ = np.log10(1 + A0["canonical"] * RR / (2 * sg**2))
yy = 8.5 + 4 * xs_ - 1.0 * L_ + rng.normal(0, 0.4, len(xs_)); b, _ = ols([xs_, L_], yy); ci = boot([xs_, L_], yy, 2)
K["M3_planted_c_minus1"] = {"c": float(b[2]), "ci": ci, "recovered": ci["q025"] <= -1 <= ci["q975"],
                            "half_width_95": (ci["q975"] - ci["q025"]) / 2}
say(f"  K0 W(a0=0)=W_King {K['K0_W_a0_to_0']}; textbook M_sigma(Ob/Om) log {K['K0_textbook_Msigma_logM200']:.3f}; t0 within 1 % {K['K0_t0_within_1pc']}")
say(f"  K1 planted 4 -> {k1['4.0']['slope']:.2f} rec {k1['4.0']['recovered']}; planted 5 -> {k1['5.0']['slope']:.2f} rec {k1['5.0']['recovered']}")
say(f"  M3 planted c = -1 -> {b[2]:.2f} [95% {ci['q025']:.2f}, {ci['q975']:.2f}] recovered {K['M3_planted_c_minus1']['recovered']}")
OUT["controls"] = K
OUT["a0"] = A0
OUT["mutate"] = MUT

ok = True
if MUT:
    main = json.load(open(HERE / "bhr1.json"))
    bite = {"M1_c_moves_gt_0p5": all(abs(R1L[f]["c"] - main["R1_low_sigma"][f]["c"]) > 0.5 for f in A0),
            "M2_norm_plus1dex": abs(pred_norm["rule5"] - (K["K0_textbook_Msigma_logM200"] + 1)) < 0.01,
            "M4_Q_lt_1_appears": any(R3[f]["n_Q_lt_1"] > 0 for f in A0)}
    OUT["bites"] = bite; say(f"MUTATE bites: {bite}")
    ok = all(bite.values())
name = "bhr1_MUTATE" if MUT else "bhr1"
json.dump(OUT, open(HERE / f"{name}.json", "w"), indent=1, default=float)
open(HERE / f"{name}.out", "w").write("\n".join(LINES) + "\n")
sys.exit(0 if ok else 1)

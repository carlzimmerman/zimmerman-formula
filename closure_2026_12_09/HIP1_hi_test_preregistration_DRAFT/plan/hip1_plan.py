#!/usr/bin/env python3
"""HIP1 plan: feasibility ranking, frozen stratified subset, power argument and radiometer time estimates for a
resolved-HI test of the 105 gas-rich ultra-diffuse galaxies (HUDs) behind gate G10c.

  nice -n 17 python3 -I -B closure_2026_12_09/HIP1_hi_test_preregistration_DRAFT/plan/hip1_plan.py

Reads committed repository files read-only (paths relative to this file); writes plan_numbers.json and
targets_ranked_97.csv beside itself. No network. Every facility number below is a nominal value, TO CONFIRM WITH THE
OFFICIAL CALCULATORS (VLA Exposure Calculator; MeerKAT sensitivity calculator / call documentation).
The subset rule and its output are frozen by the commit that adds this file, before any resolved data exist.
The subset is chosen on the canonical footing's J-corner residual; alt-footing numbers are reported beside, never pooled.
kappa = 1/2 and 5.41 FITTED. Adopts nothing; changes no gate word."""
import csv, math, os, json, statistics as st

OUT = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(OUT, "..", "..", ".."))
DATA = os.path.join(REPO, "real_research/data")

def vtab(fn):
    L = [l.rstrip("\n").split("\t") for l in open(fn) if not l.startswith("#") and l.strip()]
    h = [x.strip() for x in L[0]]
    return [dict(zip(h, [x.strip() for x in r])) for r in L[3:]]

HCRJ = json.load(open(os.path.join(REPO, "closure_2026_12_08/HCR1_hud_joint_corner/hcr1.json")))
SMRJ = json.load(open(os.path.join(REPO, "closure_2026_12_09/SMR1_hi_size_mass_radius_g10c/numbers.json")))
tg = list(csv.DictReader(open(os.path.join(REPO, "deepseek_push/AGENTS_2026_12_09_WAVE8/RHI_MEASURE/targets_105.csv"))))
lei = {r["AGC"]: r for r in vtab(os.path.join(DATA, "alfalfa_huds_leisman2017.tsv"))}
names = {r["AGC"].replace("AGC ", "") for r in tg}
dur = {r["AGC"]: r for r in vtab(os.path.join(DATA, "alfalfa_sdss_durbala2020_t1.tsv")) if r["AGC"] in names}
hcr = {r["name"]: r for r in csv.DictReader(open(os.path.join(REPO, "closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv")))}
smr = {r["AGC"]: r for r in csv.DictReader(open(os.path.join(REPO, "closure_2026_12_09/SMR1_hi_size_mass_radius_g10c/rows.csv")))}

# ---------------- facility numbers (NOMINAL, TO CONFIRM) ----------------
F21 = 1420.405751e6           # Hz
DV = 20.0                     # km/s, column-density channel
DNU = F21 * DV / 2.99792458e5 # Hz (~94.8 kHz)
FAC = {
    # name: SEFD [Jy], N antennas, correlator eff, kinematic beam bk [arcsec] and its weighting noise penalty vs natural,
    # penalty for the 20" tapered cube, overhead factor (calibrators, slews), usable Dec range
    "VLA-C":   dict(sefd=420.0, N=27, eta=0.93, bk=12.5, wpen=1.3, tpen=1.1, ovh=1.25, dec=(-30, 90)),
    "MeerKAT": dict(sefd=443.0, N=64, eta=1.00, bk=10.0, wpen=1.8, tpen=1.2, ovh=1.20, dec=(-90, 20)),
}
def sigma_hr(f):
    """1-sigma mJy/beam in one 20 km/s channel, 1 h on source, natural weighting, dual pol."""
    p = FAC[f]
    return 1e3 * p["sefd"] / (p["eta"] * math.sqrt(2 * p["N"] * (p["N"] - 1) * DNU * 3600.0))

def TB_per_mJy(beam):  # K per mJy/beam, circular Gaussian beam FWHM [arcsec], lambda 21.1 cm
    return 1.36 * 21.106**2 / beam**2

# Two-tier science requirement (one observation, two images):
#  (K) kinematic cube at the facility's beam bk: 3-sigma N_HI = 2.5e20 cm^-2 (~2 Msun/pc^2) per 20 km/s,
#      enough for 3D tilted-ring fitting of the inner disc (UDG peaks ~3-6 Msun/pc^2);
#  (R) tapered 20" cube: 3-sigma N_HI = 1.0e20 cm^-2 (~0.8 Msun/pc^2) per 20 km/s, so the 1 Msun/pc^2 isophote
#      (R_HI) is detected at >= 3.75 sigma face-on. On-source time = max of the two.
NHI_K, NHI_R, B_R = 2.5e20, 1.0e20, 20.0
def sigma_req_mJy(beam, nhi3):
    sT = nhi3 / 3.0 / (1.823e18 * DV)   # K
    return sT / TB_per_mJy(beam)

def hours(f):
    p = FAC[f]
    tK = (sigma_hr(f) * p["wpen"] / sigma_req_mJy(p["bk"], NHI_K))**2
    tR = (sigma_hr(f) * p["tpen"] / sigma_req_mJy(B_R, NHI_R))**2
    t_on = max(tK, tR)
    return t_on, t_on * p["ovh"], tK, tR

# ---------------- per-object error model for the residual D (dex in acceleration) ----------------
SIG_INT = 0.08   # intrinsic + modelling (pressure support, non-circular) scatter per object, dex
SIG_DIST = 0.05  # flow-model distance, dex (g_obs ~ 1/D; g_pred deep regime ~ D^0)
SIG_MB = 0.06    # baryonic mass (flux 10 %, M/L, helium) -> 0.5 x 0.06 in g_pred
SIG_VMEAS = 0.03 # rotation amplitude from 3D fitting at V~30 km/s, dex in V
SIG_SYS = 0.05   # common floor that does not average down (distance scale, a0, helium), dex

def sig_incl_deg(nb):  # kinematic-inclination error vs beams per R_HI (3D tilted-ring fitting; nominal)
    return 4.0 if nb >= 4 else (6.0 if nb >= 3 else (9.0 if nb >= 2 else 15.0))

def sigma_D(i_deg, nb):
    si = math.radians(sig_incl_deg(nb)); i_deg = max(i_deg, 15.0)
    s_logV_i = si / math.tan(math.radians(i_deg)) / math.log(10)
    sv = math.hypot(s_logV_i, SIG_VMEAS)
    return math.sqrt((2 * sv)**2 + SIG_DIST**2 + (0.5 * SIG_MB)**2 + SIG_INT**2)

def opt_incl(ba, q0=0.2):
    ba = max(min(ba, 1.0), q0 + 1e-6)
    return math.degrees(math.acos(math.sqrt((ba**2 - q0**2) / (1 - q0**2))))

rows = []
for r in tg:
    agc = r["AGC"].replace("AGC ", "")
    L, Du, H, S = lei[agc], dur.get(agc), hcr[r["AGC"]], smr[r["AGC"]]
    D = float(r["dist_Mpc"]); dec = float(r["Dec_deg"])
    Rw = float(S["R_HI_w16_kpc"]); Rc = float(r["R_HI_cal_kpc"])
    th_c = Rc / D * 206.265; th_w = Rw / D * 206.265          # arcsec, radius
    ba = float(Du["b/a"]) if Du and Du.get("b/a") else float("nan")
    iopt = opt_incl(ba) if ba == ba else float("nan")
    W50 = float(L["W50"]); SdV = float(L["SdV"])
    peak = 1e3 * SdV / W50                                       # mJy, mean over profile
    fac = "MeerKAT" if dec <= FAC["MeerKAT"]["dec"][1] else "VLA-C"
    nb = th_w / FAC[fac]["bk"]                                   # conservative: raw W16 radius, facility beam
    rows.append(dict(AGC=r["AGC"], RA=float(r["RA_deg"]), Dec=dec, D=D, logMHI=float(r["logMHI"]),
                     rh=float(r["rh_kpc"]), R_HI_w16=Rw, R_HI_cal=Rc, th_w16=th_w, th_cal=th_c,
                     beams_k=nb, beams15=th_w / 15.0, beams10=th_w / 10.0, W50=W50, SdV=SdV, peak_mJy=peak, ba=ba, i_opt=iopt,
                     D_B_J=float(H["D_B_can_J"]), D_B_alt_J=float(H["D_B_alt_J"]), D_LCDM_J=float(H["D_LCDM_R1NFW_J"]), D_N_J=float(H["D_N_J"]),
                     status=r["status"], fac_pref=fac))

# ---------------- ranking (feasibility only; the residual D is NOT used to choose) ----------------
def score(x):
    if x["status"].startswith("resolved"): return -1e9
    s = min(x["beams_k"], 4.0) * 1.0                       # resolution, saturating at 4 beams/radius
    s += 0.5 * min(math.log10(max(x["SdV"], 1e-3) / 0.3), 1.0)  # integrated flux (Jy km/s), saturating
    i = x["i_opt"]
    if i == i:
        s += 1.0 if 40 <= i <= 80 else (0.3 if 30 <= i < 40 else -1.0)   # inclination window
    s += 0.2 if x["Dec"] > -10 else 0
    return s

for x in rows:
    x["score"] = score(x)
cand = sorted([x for x in rows if not x["status"].startswith("resolved")], key=lambda x: -x["score"])
for k, x in enumerate(cand, 1):
    x["rank"] = k

TH = {f: hours(f) for f in FAC}

# ---------------- power argument ----------------
def n_for_5sigma(delta, sig_obj, sig_sys=SIG_SYS, nsig=5.0):
    need = (delta / nsig)**2 - sig_sys**2
    return math.inf if need <= 0 else math.ceil(sig_obj**2 / need)

sigs = [sigma_D(x["i_opt"] if x["i_opt"] == x["i_opt"] else 55.0, x["beams_k"]) for x in cand]
for x, s in zip(cand, sigs):
    x["sigma_D"] = s
# Stratified subset: a pick on feasibility alone is biased (the most extended HUDs carry milder residuals).
# Rule (frozen here, before any new data): split the 105 at the quartiles of the record's J-corner residual
# D_B_J; in each quartile take the 4 best-feasibility unresolved HUDs with optical i in [40, 80] deg.
SUB_N = 16
qs = st.quantiles([x["D_B_J"] for x in rows], n=4)
def quart(d): return sum(d > q for q in qs)
sub = []
for qq in range(4):
    pool = [x for x in cand if quart(x["D_B_J"]) == qq and x["i_opt"] == x["i_opt"] and 40 <= x["i_opt"] <= 80]
    sub += pool[:4]
sub.sort(key=lambda x: x["rank"])
# Reserves (frozen with the subset): in each quartile, the next two best-feasibility HUDs meeting the same window.
RES_N = 2
res = []
for qq in range(4):
    pool = [x for x in cand if quart(x["D_B_J"]) == qq and x["i_opt"] == x["i_opt"] and 40 <= x["i_opt"] <= 80]
    res += pool[4:4 + RES_N]
res.sort(key=lambda x: x["rank"])
for x in cand: x["in_subset"] = int(x in sub); x["reserve"] = int(x in res); x["D_quartile"] = quart(x["D_B_J"]) + 1
sig_med = st.median(x["sigma_D"] for x in sub)
power = {}
DELTAS = {}
for fo in ("canonical", "alt"):
    DELTAS[f"route L like-for-like, {fo}"] = SMRJ["routes"][f"{fo}|L  like-for-like, c_S R_HI"]["best105"]
    DELTAS[f"HCR1 J corner, {fo}"] = HCRJ["corner_J"][fo]["boot"]["median"]
    DELTAS[f"HCR1 J+ corner, {fo}"] = HCRJ["corner_JP"][fo]["boot"]["median"]
SIGS = (0.15, round(sig_med, 2), 0.25, 0.30)
for name, delta in DELTAS.items():
    power[name] = {"delta": round(delta, 3), **{f"{s:.2f}": n_for_5sigma(abs(delta), s) for s in SIGS}}
power["floor_limit_abs_delta"] = round(5 * SIG_SYS, 3)   # below this |delta| no sample size reaches 5 sigma
def z_at(delta, n):   # significance of a true offset delta with n graded objects at the subset's median sigma_D
    return abs(delta) / math.sqrt(sig_med**2 / n + SIG_SYS**2)
z13 = {k: round(z_at(v, 13), 1) for k, v in DELTAS.items()}
sig_mean16 = math.sqrt(sum(x["sigma_D"]**2 for x in sub) / len(sub)**2 + SIG_SYS**2)
sig_mean13 = math.sqrt(st.mean(x["sigma_D"]**2 for x in sub) / 13 + SIG_SYS**2)
dBL = [x["D_B_J"] - x["D_LCDM_J"] for x in sub]
dBL_all = [x["D_B_J"] - x["D_LCDM_J"] for x in rows]

# inclination survival after the kinematic cut i >= 35 deg (random orientation: P = cos 35)
p35 = math.cos(math.radians(35))
exp_graded = SUB_N * p35

out = dict(
    facility_nominal=FAC, dnu_Hz=DNU,
    sigma_1h_mJy_20kms={f: round(sigma_hr(f), 3) for f in FAC},
    hours_per_target={f: dict(on_source=round(v[0], 2), charged=round(v[1], 2), kin_cube=round(v[2], 2), taper_cube=round(v[3], 2)) for f, v in TH.items()},
    sigma_required_mJy={"K_bk": {f: round(sigma_req_mJy(FAC[f]["bk"], NHI_K), 3) for f in FAC}, "R_20arcsec": round(sigma_req_mJy(B_R, NHI_R), 3)},
    theta_RHI_w16_arcsec={"median": round(st.median(x["th_w16"] for x in rows), 1),
                          "min": round(min(x["th_w16"] for x in rows), 1), "max": round(max(x["th_w16"] for x in rows), 1)},
    n_unres_beamsk_ge2=sum(1 for x in cand if x["beams_k"] >= 2),
    n_unres_beamsk_ge2p5=sum(1 for x in cand if x["beams_k"] >= 2.5),
    sigma_mean_16=round(sig_mean16, 3), sigma_mean_13=round(sig_mean13, 3),
    D_quartile_edges=[round(q, 3) for q in qs],
    n_unres_beams15_ge3=sum(1 for x in cand if x["beams15"] >= 3),
    n_unres_beams15_ge2=sum(1 for x in cand if x["beams15"] >= 2),
    n_unres_beams10_ge3=sum(1 for x in cand if x["beams10"] >= 3),
    n_meerkat_ok=sum(1 for x in cand if x["fac_pref"] == "MeerKAT"),
    median_sigma_D_top16=round(sig_med, 3), power_N_for_5sigma=power,
    subset_N=SUB_N, expected_graded_after_i35=round(exp_graded, 1),
    B_minus_LCDM_subset={"median": round(st.median(dBL), 3), "stdev": round(st.pstdev(dBL), 3)},
    B_minus_LCDM_all105={"median": round(st.median(dBL_all), 3), "stdev": round(st.pstdev(dBL_all), 3)},
    D_B_J_subset_median=round(st.median(x["D_B_J"] for x in sub), 3),
    D_B_J_all_median=round(st.median(x["D_B_J"] for x in rows), 3),
    D_B_alt_J_subset_median=round(st.median(x["D_B_alt_J"] for x in sub), 3),
    D_B_alt_J_all_median=round(st.median(x["D_B_alt_J"] for x in rows), 3),
    D_LCDM_J_subset_median=round(st.median(x["D_LCDM_J"] for x in sub), 3),
    D_B_J_feasibility_top16_median=round(st.median(x["D_B_J"] for x in cand[:SUB_N]), 3),
    n_rows=len(rows), n_resolved=sum(1 for x in rows if x["status"].startswith("resolved")), n_unresolved=len(cand),
    n_below_newton_J=sum(1 for x in rows if x["D_N_J"] < 0),
    p_survive_i35=round(p35, 2), z_at_13_graded=z13, sig_sys_floor=SIG_SYS,
    reserves=[x["AGC"] for x in res], reserves_per_quartile=RES_N,
    sigma_D_subset_range=[round(min(x["sigma_D"] for x in sub), 2), round(max(x["sigma_D"] for x in sub), 2)],
    S_HI_range_all=[round(min(x["SdV"] for x in rows), 2), round(max(x["SdV"] for x in rows), 2)],
    Dec_range_all=[round(min(x["Dec"] for x in rows), 1), round(max(x["Dec"] for x in rows), 1)],
    beams_subset_range=[round(min(x["beams_k"] for x in sub), 1), round(max(x["beams_k"] for x in sub), 1)],
)

cols = ["rank", "AGC", "RA", "Dec", "D", "logMHI", "rh", "R_HI_w16", "R_HI_cal", "th_w16", "th_cal", "beams_k", "beams15", "beams10",
        "W50", "SdV", "peak_mJy", "ba", "i_opt", "sigma_D", "fac_pref", "score", "D_quartile", "in_subset", "reserve", "D_B_J", "D_B_alt_J", "D_LCDM_J", "D_N_J"]
with open(os.path.join(OUT, "targets_ranked_97.csv"), "w", newline="") as f:
    w = csv.writer(f); w.writerow(cols)
    for x in cand:
        w.writerow([x.get(c, "") if not isinstance(x.get(c), float) else f"{x[c]:.3f}" for c in cols])

# subset time budget
budget = []
tot = 0.0
for x in sub:
    f = x["fac_pref"]; a, b = TH[f][0], TH[f][1]
    budget.append((x["AGC"], f, a, b)); tot += b
by_fac = {f: sum(b for (_, ff, _, b) in budget if ff == f) for f in FAC}
allvla = SUB_N * TH["VLA-C"][1]
out.update(subset=[x["AGC"] for x in sub], subset_total_h_charged=round(tot, 1),
           subset_by_facility_h=({f: round(v, 1) for f, v in by_fac.items()}),
           subset_n_by_facility={f: sum(1 for (_, ff, _, _) in budget if ff == f) for f in FAC},
           subset_all_VLA_h=round(allvla, 1))
def _safe(o):
    if isinstance(o, float) and math.isinf(o): return None   # "not reachable" (JSON has no infinity)
    if isinstance(o, dict): return {k: _safe(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [_safe(v) for v in o]
    return o
out = _safe(out)
json.dump(out, open(os.path.join(OUT, "plan_numbers.json"), "w"), indent=1, sort_keys=True)

print(json.dumps(out, indent=1, sort_keys=True))
print("\nSubset:")
for x in sub:
    print(f'{x["rank"]:3d} {x["AGC"]:11s} Q{x["D_quartile"]} {x["Dec"]:+6.1f} {x["D"]:5.0f} {x["th_w16"]:5.1f} {x["beams_k"]:4.2f} {x["SdV"]:5.2f} {x["i_opt"]:5.1f} {x["sigma_D"]:.3f} {x["fac_pref"]:7s} {x["D_B_J"]:+.3f} {x["D_LCDM_J"]:+.3f}')
print("\nTop 24 (rank AGC Dec D th_w16 beams15 SdV i_opt sigma_D fac D_B_J):")
for x in cand[:24]:
    print(f'{x["rank"]:3d} {x["AGC"]:11s} {x["Dec"]:+6.1f} {x["D"]:5.0f} {x["th_w16"]:5.1f} {x["beams_k"]:4.2f} '
          f'{x["SdV"]:5.2f} {x["i_opt"]:5.1f} {x["sigma_D"]:.3f} {x["fac_pref"]:7s} {x["D_B_J"]:+.3f} Q{x["D_quartile"]}')

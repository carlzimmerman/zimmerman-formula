"""MSA1: the law's a0(z) = (c/2) sqrt(G rho_DE(z)) on the MSA-3D JWST/NIRSpec discs (arXiv:2606.27853v2).
TEST lane; adopts nothing. Criteria: FROZEN_CRITERIA.md (written before this script).

usage: python3 -I -B msa1.py <lane_dir> <src_dir> <mode>     mode in {canonical, alt, MUT, NULL}
<src_dir> is the extracted arXiv source (holds tables/ and aa_main.tex).
"""
import hashlib, itertools, json, math, os, re, sys

import numpy as np
from scipy import optimize
from scipy.special import i0e, i1e, k0e, k1e

lane, src, MODE = sys.argv[1], sys.argv[2], sys.argv[3]
assert MODE in ("canonical", "alt", "MUT", "NULL"), MODE

SHA = {"tables/galaxy_parameters.tbl": "df75d29528f19d473ecd0b7234bcb313f0ce886a0c7e89736c0612c414fde60a",
       "tables/fitted_parameters_v14.tbl": "e6ccd82d0c2dad64dfbd499a350fab5c51e058ee6a7d378a3d9be25dae9fe761",
       "tables/fitted_parameters_stat_sys_v14.tbl": "ee2d92f470f114c720547899f995c79b81906b4ad5d661205996fcd9012e0788"}
TXT = {}
for k, h in SHA.items():
    raw = open(os.path.join(src, k), "rb").read()
    got = hashlib.sha256(raw).hexdigest()
    if got != h:
        sys.exit(f"{k}: sha256 {got} != frozen {h}")
    TXT[k] = raw.decode("utf-8")

# ------------------------------------------------------------------ constants (SI)
G, MSUN, KPC, C_SI, MPC = 6.67430e-11, 1.98892e30, 3.085678e19, 299792458.0, 3.085678e22
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
CPL = {"Pan": (-0.838, -0.62), "DES5": (-0.752, -0.86), "Uni": (-0.667, -1.09)}
CASES = ["L", "D-Pan", "D-DES5", "D-Uni"]
T18 = dict(A=0.12, B=-3.62, F=0.66, C=0.53, D=-0.35)       # Tacconi 2018 Table 3b best, beta=2, S14
HI_A, HI_B, HE = 10.183, 0.32, 1.38                        # Chowdhury 2022 Eq. 1; helium factor
W16_A, W16_B = 0.506, -3.293                               # Wang 2016 size-mass (quoted)
RE_BULGE = 1.0                                              # kpc
LN10 = math.log(10.0)
ZREF = 1.1


# ------------------------------------------------------------------ parsing
def cells(line):
    line = line.split("\\\\")[0]
    return [c.strip() for c in line.split("&")]


def val(cell):
    """returns (value, err_plus, err_minus, limit_flag)"""
    s = cell.replace("\\,", "").replace("$", "")
    m = re.match(r"\s*([<>]?)\s*(-?[\d.]+)", s)
    if not m:
        return (float("nan"), float("nan"), float("nan"), "")
    v = float(m.group(2))
    errs = re.findall(r"\^\{\+([\d.]+)\}_\{-([\d.]+)\}", s)
    if errs:
        ep = math.sqrt(sum(float(a) ** 2 for a, _ in errs)) if len(errs) > 1 else float(errs[0][0])
        em = math.sqrt(sum(float(b) ** 2 for _, b in errs)) if len(errs) > 1 else float(errs[0][1])
    else:
        ep = em = float("nan")
    return (v, ep, em, m.group(1))


def gid(cell):
    m = re.search(r"\\texttt\{(\d+)", cell)
    return m.group(1) if m else None


def parse(txt, ncol_min):
    out, sample = {}, None
    for line in txt.splitlines():
        if line.strip().startswith("%"):
            continue
        if "Golden sample" in line:
            sample = "golden"
        elif "Good sample" in line:
            sample = "good"
        c = cells(line)
        if len(c) >= ncol_min and gid(c[0]):
            out[gid(c[0])] = (sample, c)
    return out


T1 = parse(TXT["tables/galaxy_parameters.tbl"], 7)
T3 = parse(TXT["tables/fitted_parameters_v14.tbl"], 12)
TS = parse(TXT["tables/fitted_parameters_stat_sys_v14.tbl"], 7)

GAL = []
for g, (samp, c) in T3.items():
    if g not in T1:
        continue
    c1 = T1[g][1]
    z = val(c[1])[0]
    logm = val(c1[4])[0]
    sfr = val(c1[5])[0]
    re_ = val(c[4])[0]
    s0 = val(c[5])
    vr = val(c[6])
    fdm = val(c[8])
    bt = val(c[10])
    lmb = val(TS[g][1][6]) if g in TS else (float("nan"),) * 3 + ("",)
    rec = dict(id=g, sample=samp, z=z, logm=logm, sfr=sfr, re=re_, s0=s0[0],
               s0e=0.5 * (s0[1] + s0[2]), v=vr[0], ve=0.5 * (vr[1] + vr[2]), fdm=fdm[0],
               bt=bt[0], bt_flag=bt[3], logmbar_fit=lmb[0], logmbar_flag=lmb[3])
    if all(np.isfinite([z, logm, sfr, re_, s0[0], vr[0], vr[1], vr[2]])):
        GAL.append(rec)
GAL.sort(key=lambda r: (r["sample"] != "golden", r["z"]))
N_GOLD = sum(r["sample"] == "golden" for r in GAL)


# ------------------------------------------------------------------ law and physics
def f_of(case, z):
    z = np.asarray(z, float)
    if case == "L":
        return np.ones_like(z)
    w0, wa = CPL[case[2:]]
    F = (1 + z) ** (3 * (1 + w0 + wa)) * np.exp(-3 * wa * z / (1 + z))
    return np.sqrt(F)


def g_law(gb, a0):
    return 0.5 * (gb + np.sqrt(gb * gb + 4 * a0 * gb))


def v2_freeman(M_kg, Rd_m, R_m):
    y = R_m / (2 * Rd_m)
    bes = i0e(y) * k0e(y) - i1e(y) * k1e(y)
    return 2 * G * M_kg / Rd_m * y * y * bes


def v2_hernquist(M_kg, a_m, R_m):
    return G * M_kg * R_m / (R_m + a_m) ** 2


def t_c(z):
    L = math.log10(1 + z)
    return 10 ** (1.143 - 1.026 * L - 0.599 * L ** 2 + 0.528 * L ** 3)


def mu_t18(z, logm, sfr):
    tc = t_c(z)
    lssfr_ms = (-0.16 - 0.026 * tc) * (logm + 0.025) - (6.51 - 0.11 * tc) + 9.0   # log Gyr^-1
    lssfr = math.log10(sfr) - logm + 9.0
    dms = lssfr - lssfr_ms
    lmu = T18["A"] + T18["B"] * (math.log10(1 + z) - T18["F"]) ** 2 + T18["C"] * dms + T18["D"] * (logm - 10.7)
    return 10 ** lmu


def hi_disc(logm):
    mhi = HE * 10 ** (HI_A + HI_B * (logm - 10.0))
    d_hi_kpc = 10 ** (W16_A * math.log10(mhi / HE) + W16_B)          # Wang: D_HI from M_HI (hydrogen)
    r_pc = 0.5 * d_hi_kpc * 1e3
    rhs = 2 * math.pi * r_pc ** 2 * 1.0 / (mhi / HE)                 # Sigma_HI = 1 Msun/pc^2 at R_HI (hydrogen)
    flag = ""
    if rhs >= 4 * math.exp(-2):
        x, flag = 2.0, "no root; h = R_HI/2"
    else:
        x = optimize.brentq(lambda x: x * x * math.exp(-x) - rhs, 2.0, 60.0)
    h_kpc = r_pc / 1e3 / x
    return mhi, h_kpc, flag


for r in GAL:
    r["mu_mol"] = mu_t18(r["z"], r["logm"], r["sfr"])
    r["mhi"], r["h_hi"], r["hi_flag"] = hi_disc(r["logm"])
    r["Rd"] = r["re"] / 1.678
    r["R"] = 2.2 * r["Rd"]


def baryons(r, R_kpc, dml=0.0, dimf=0.0, mmol=1.0, hi=True, mbar_override=None):
    """g_bar at R (SI)"""
    ms = 10 ** (r["logm"] + dml + dimf)
    mg = r["mu_mol"] * 10 ** r["logm"] * mmol
    mb = ms + mg if mbar_override is None else mbar_override
    bt = min(max(r["bt"], 0.0), 1.0)
    R = R_kpc * KPC
    v2 = v2_freeman((1 - bt) * mb * MSUN, r["Rd"] * KPC, R) + v2_hernquist(bt * mb * MSUN, RE_BULGE / 1.8153 * KPC, R)
    if hi and mbar_override is None:
        v2 = v2 + v2_freeman(r["mhi"] * MSUN, r["h_hi"] * KPC, R)
    return v2 / R


def vc_obs(r, k):
    v2 = (r["v"] * 1e3) ** 2 + k * (r["s0"] * 1e3) ** 2 * (r["R"] / r["Rd"])
    vc = math.sqrt(v2)
    num = math.hypot((r["v"] * 1e3) * (r["ve"] * 1e3), k * (r["R"] / r["Rd"]) * (r["s0"] * 1e3) * (r["s0e"] * 1e3))
    return vc, num / (v2 * LN10)


def vlaw(gb, R_kpc, a0):
    return np.sqrt(g_law(gb, a0) * R_kpc * KPC)


# ------------------------------------------------------------------ statistics
def wmean(r, s):
    w = 1 / s ** 2
    m = np.sum(w * r) / np.sum(w)
    e = math.sqrt(1 / np.sum(w))
    chi2 = float(np.sum(w * (r - m) ** 2))
    dof = len(r) - 1
    infl = math.sqrt(max(1.0, chi2 / dof))
    return float(m), e * infl, chi2, dof


def wslope(x, y, s):
    w = 1 / s ** 2
    A = np.vstack([np.ones_like(x), x]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    p = cov @ (A.T @ (w * y))
    chi2 = float(np.sum(w * (y - A @ p) ** 2))
    dof = len(x) - 2
    infl = math.sqrt(max(1.0, chi2 / dof))
    return float(p[1]), math.sqrt(cov[1, 1]) * infl


def ls_slope(x, y):
    return float(np.polyfit(x, y, 1)[0])


LNA_LO, LNA_HI = math.log(1e-12), math.log(1e-8)


def fit_a0z(vobs, sig, gb, R, z):
    """fit ln a0 = lnA + s (z - ZREF) inside the law; return s, sigma_s, lnA, chi2min, scale"""
    lv = np.log10(vobs)

    def chi2(p):
        lna = np.clip(p[0] + p[1] * (z - ZREF), LNA_LO, LNA_HI)
        return float(np.sum(((lv - np.log10(vlaw(gb, R, np.exp(lna)))) / sig) ** 2))

    best = None
    for s0 in (-1.0, 0.0, 1.0):
        res = optimize.minimize(chi2, [math.log(1e-10), s0], method="Nelder-Mead",
                                options={"xatol": 1e-7, "fatol": 1e-9, "maxiter": 20000})
        if best is None or res.fun < best.fun:
            best = res
    lnA, s = best.x
    c0 = best.fun
    dof = len(z) - 2
    scale = max(1.0, c0 / dof)

    def prof(sv):
        r = optimize.minimize_scalar(lambda la: chi2([la, sv]), bounds=(LNA_LO - 5, LNA_HI + 5), method="bounded",
                                     options={"xatol": 1e-8})
        return (r.fun - c0) / scale - 1.0

    def edge(sign):
        step = 0.05
        x = s
        for _ in range(400):
            x2 = x + sign * step
            if prof(x2) > 0:
                return optimize.brentq(prof, x, x2) if sign > 0 else optimize.brentq(prof, x2, x)
            x = x2
            step *= 1.3
        return float("inf") * sign

    hi, lo = edge(+1), edge(-1)
    sig_s = 0.5 * (hi - lo)
    return float(s), float(sig_s), float(lnA), float(c0), float(scale)


def word(p0, pmin, pmax):
    if p0 <= 2:
        return "PASSES" if pmax <= 3 else "PASSES, FRAGILE"
    if p0 > 3 and pmin > 3:
        return "STILL FAILS"
    if p0 > 3 and 2 < pmin <= 3:
        return "STILL FAILS, FRAGILE"
    return "NO VERDICT"


# ------------------------------------------------------------------ one configuration
def evaluate(cfg, a0foot, case, gals, vobs_override=None, sig_override=None, want_fit=True):
    dml, dimf, mmol, hi, k = cfg["dml"], cfg["dimf"], cfg["mmol"], cfg["hi"], cfg["k"]
    z = np.array([r["z"] for r in gals])
    R = np.array([r["R"] for r in gals])
    gb = np.array([baryons(r, r["R"], dml, dimf, mmol, hi) for r in gals])
    gb_up = np.array([baryons(r, r["R"], dml + 0.2, dimf, mmol * 10 ** 0.2, hi) for r in gals])
    a0 = a0foot * f_of(case, z)
    vl = vlaw(gb, R, a0)
    vl_up = vlaw(gb_up, R, a0)
    sM = np.log10(vl_up / vl)
    vo, sV = zip(*[vc_obs(r, k) for r in gals])
    vo, sV = np.array(vo), np.array(sV)
    if vobs_override is not None:
        vo = vobs_override
    sig = np.sqrt(sV ** 2 + sM ** 2) if sig_override is None else sig_override
    res = np.log10(vo / vl)
    mR, eR, chi2R, dofR = wmean(res, sig)
    out = dict(mean_r=mR, sig_r=eR, P_R=abs(mR) / eR, chi2_R=chi2R, dof_R=dofR)
    bZ, eZ = wslope(z, res, sig)
    out.update(slope_Z=bZ, sig_Z=eZ, P_Z=abs(bZ) / eZ)
    s_law = ls_slope(z, np.log(f_of(case, z)))
    s_md = ls_slope(z, np.log(1.00 + 1.59 * z))
    out.update(s_law=s_law, s_md=s_md)
    if want_fit:
        s, ss, lnA, c0, scale = fit_a0z(vo, sig, gb, R, z)
        out.update(s=s, sig_s=ss, A_fit=math.exp(lnA), chi2_A=c0, scale_A=scale,
                   P_A=abs(s - s_law) / ss, P_A_vs_md=abs(s - s_md) / ss, sep_law_const=abs(s_law) / ss,
                   sep_md_law=abs(s_md - s_law) / ss)
    # Newton twin
    vn = np.sqrt(gb * R * KPC)
    sMn = 0.5 * np.log10(gb_up / gb)
    sign = np.sqrt(sV ** 2 + sMn ** 2)
    rn = np.log10(vo / vn)
    mN, eN, _, _ = wmean(rn, sign)
    bN, ebN = wslope(z, rn, sign)
    out.update(newton_mean=mN, newton_sig=eN, newton_P_R=abs(mN) / eN, newton_slope=bN, newton_P_Z=abs(bN) / ebN)
    # constant-a0 MOND twin
    vm = vlaw(gb, R, 1.2e-10)
    rm = np.log10(vo / vm)
    mM, eM, _, _ = wmean(rm, sig)
    out.update(mond12_mean=mM, mond12_sig=eM, mond12_P_R=abs(mM) / eM)
    out["_res"] = res
    out["_sig"] = sig
    out["_vo"] = vo
    out["_vl"] = vl
    out["_gb"] = gb
    return out


PUB = dict(dml=0.0, dimf=0.0, mmol=1.0, hi=True, k=1.2, sample="golden")
GRID = [dict(dml=a, dimf=b, mmol=c, hi=d, k=e, sample=f) for a, b, c, d, e, f in
        itertools.product([-0.15, 0.0, 0.15], [0.0, 0.24], [0.0, 10 ** -0.3, 1.0, 10 ** 0.3], [False, True],
                          [0.0, 1.2, 2.0], ["golden", "all"])]


def pick(sample):
    return [r for r in GAL if sample == "all" or r["sample"] == "golden"]


lines = []
P = lambda *a: lines.append(" ".join(str(x) for x in a))
OUT = {"mode": MODE, "criteria": "FROZEN_CRITERIA.md", "n_golden": N_GOLD, "n_all": len(GAL)}

# ------------------------------------------------------------------ known answers
ka = {}
z_md = np.array([0.502, 1.274])
ka["KA1"] = bool(np.all(np.abs(f_of("D-Pan", z_md) - [1.032, 0.958]) <= 6e-4) and
                 np.all(np.abs(f_of("D-Uni", z_md) - [1.088, 0.983]) <= 6e-4))
H0 = 67.4e3 / MPC
a0c = C_SI * H0 / 2 * math.sqrt(3 * 0.685 / (8 * math.pi))
ka["KA2"] = abs(a0c / 9.3603e-11 - 1) <= 5e-4
xs = np.linspace(0.5, 5, 20001)
vv = v2_freeman(1.0, 1.0, xs) / G
ka["KA3"] = bool(0.386 <= vv.max() <= 0.388 and 2.1 <= xs[vv.argmax()] <= 2.25)
gold = pick("golden")
mus = np.array([r["mu_mol"] for r in gold])
ka["KA4"] = bool(0.7 <= np.median(mus) <= 1.1 and mus.min() >= 0.05 and mus.max() <= 2.5)


def mhi_in(r, Rk):
    x = Rk / r["h_hi"]
    return r["mhi"] * (1 - (1 + x) * math.exp(-x))


raise_hi = np.array([math.log10(1 + mhi_in(r, 2 * r["re"]) / (10 ** r["logm"] * (1 + r["mu_mol"]))) for r in gold])
ka["KA5"] = bool(0.02 <= np.median(raise_hi) <= 0.2)
ka["KA6"] = abs((200e3) ** 2 / (10 * KPC) / 1.2963e-10 - 1) <= 1e-4
off = np.array([r["logmbar_fit"] - math.log10(10 ** r["logm"] * (1 + r["mu_mol"]) + mhi_in(r, 2 * r["re"]))
                for r in gold])
ka["KA7"] = bool(-0.41 <= np.median(off) <= -0.21)
P(f"MSA1 mode {MODE}; galaxies parsed: golden {N_GOLD}, all {len(GAL)}")
P(f"KA1 f(z) vs MDZ1: D-Pan {f_of('D-Pan', z_md).round(4)} D-Uni {f_of('D-Uni', z_md).round(4)} -> {ka['KA1']}")
P(f"KA2 canonical a0 from H0, Om_L: {a0c:.5e} -> {ka['KA2']}")
P(f"KA3 Freeman max V^2 Rd/GM {vv.max():.4f} at R/Rd {xs[vv.argmax()]:.3f} -> {ka['KA3']}")
P(f"KA4 Tacconi18 M_mol/M* golden: median {np.median(mus):.3f} range {mus.min():.3f}-{mus.max():.3f} -> {ka['KA4']}")
P(f"KA5 HI(<2Re) raise median {np.median(raise_hi):.3f} dex (range {raise_hi.min():.3f}-{raise_hi.max():.3f}) -> {ka['KA5']}")
P(f"KA6 SI g(200 km/s, 10 kpc) = {(200e3) ** 2 / (10 * KPC):.5e} -> {ka['KA6']}")
P(f"KA7 fitted M_bar minus catalogue budget, golden median {np.median(off):+.3f} dex -> {ka['KA7']}")
OUT["known_answers"] = ka
OUT["KA_values"] = dict(a0c=a0c, freeman_max=float(vv.max()), mu_med=float(np.median(mus)), mu_min=float(mus.min()),
                        mu_max=float(mus.max()), hi_raise_med=float(np.median(raise_hi)), mbar_off_med=float(np.median(off)))
if N_GOLD < 15 or not all(ka.values()):
    P("NOT EVALUABLE: a known answer failed or fewer than 15 golden galaxies; no word.")
    open(os.path.join(lane, f"msa1_{MODE}.out"), "w").write("\n".join(lines) + "\n")
    json.dump(OUT, open(os.path.join(lane, f"msa1_{MODE}.json"), "w"), indent=1, default=str)
    sys.exit(0)

hi_flags = [r["id"] for r in GAL if r["hi_flag"]]
P(f"HI discs without a root (h = R_HI/2): {hi_flags}")

# ------------------------------------------------------------------ MUT / NULL
if MODE in ("MUT", "NULL"):
    a0f = FOOT["canonical"]
    gals = pick("golden")
    base = evaluate(PUB, a0f, "L", gals, want_fit=False)
    z = np.array([r["z"] for r in gals])
    R = np.array([r["R"] for r in gals])
    if MODE == "MUT":
        vmut = vlaw(base["_gb"], R, (1.00 + 1.59 * z) * 1e-10)
        o = evaluate(PUB, a0f, "L", gals, vobs_override=vmut, sig_override=base["_sig"])
        bites = o["P_A"] > 3
        P(f"MUT (a0 = (1.00 + 1.59 z)e-10 injected, case L canonical): s = {o['s']:.3f} +- {o['sig_s']:.3f}, "
          f"s_law 0, P_A = {o['P_A']:.2f} -> {'BITES' if bites else 'DOES NOT BITE (row A has no power)'}")
        OUT["MUT"] = dict(s=o["s"], sig_s=o["sig_s"], P_A=o["P_A"], bites=bool(bites), P_R=o["P_R"])
    else:
        OUT["NULL"] = {}
        for case in CASES:
            b = evaluate(PUB, a0f, case, gals, want_fit=False)
            o = evaluate(PUB, a0f, case, gals, vobs_override=b["_vl"], sig_override=b["_sig"])
            ok = o["P_R"] < 0.5 and o["P_A"] < 0.5
            P(f"NULL case {case}: P_R {o['P_R']:.3f}, P_A {o['P_A']:.3f} -> {'does not bite' if ok else 'BITES (fail)'}")
            OUT["NULL"][case] = dict(P_R=o["P_R"], P_A=o["P_A"], ok=bool(ok))
    open(os.path.join(lane, f"msa1_{MODE}.out"), "w").write("\n".join(lines) + "\n")
    json.dump(OUT, open(os.path.join(lane, f"msa1_{MODE}.json"), "w"), indent=1, default=float)
    sys.exit(0)

# ------------------------------------------------------------------ graded run
a0f = FOOT[MODE]
mut_path = os.path.join(lane, "msa1_MUT.json")
mut_bites = json.load(open(mut_path))["MUT"]["bites"] if os.path.exists(mut_path) else None
P(f"footing {MODE}: a0 = {a0f:.4e} m/s^2; MUT bites: {mut_bites}")
OUT["footing"] = a0f
OUT["mut_bites"] = mut_bites

# per-galaxy table (as published, case L)
gals = pick("golden")
pub = evaluate(PUB, a0f, "L", pick("all"), want_fit=False)
P("\nper galaxy (as published, case L; all 30, golden first): id z logM* mu_mol M_HI R(kpc) V_rot sig0 Vc_obs "
  "V_bar V_law r=log(Vc/V_law) sigma f_DM(paper) f_DM(law,Re)")
OUT["per_galaxy"] = []
for i, r in enumerate(pick("all")):
    gb_re = baryons(r, r["re"])
    a0z = a0f
    fl = 1 - gb_re / g_law(gb_re, a0z)
    vb = math.sqrt(pub["_gb"][i] * r["R"] * KPC) / 1e3
    row = dict(id=r["id"], sample=r["sample"], z=r["z"], logm=r["logm"], mu_mol=r["mu_mol"], mhi=r["mhi"], R=r["R"],
               v=r["v"], s0=r["s0"], vc=pub["_vo"][i] / 1e3, vbar=vb, vlaw=pub["_vl"][i] / 1e3,
               r=float(pub["_res"][i]), sig=float(pub["_sig"][i]), fdm_paper=r["fdm"], fdm_law=float(fl))
    OUT["per_galaxy"].append(row)
    P(f"{r['id']:>6s} {r['sample'][:4]} {r['z']:.3f} {r['logm']:.2f} {r['mu_mol']:.2f} {math.log10(r['mhi']):.2f} "
      f"{r['R']:.2f} {r['v']:.0f} {r['s0']:.1f} {row['vc']:.1f} {vb:.1f} {row['vlaw']:.1f} {row['r']:+.3f} "
      f"{row['sig']:.3f} {r['fdm']:.2f} {fl:.2f}")

# row F
fl_g = np.array([p["fdm_law"] for p in OUT["per_galaxy"] if p["sample"] == "golden"])
fp_g = np.array([p["fdm_paper"] for p in OUT["per_galaxy"] if p["sample"] == "golden"])
fK = []
for r in gals:
    mb = 10 ** r["logmbar_fit"]
    gbk = baryons(r, r["re"], mbar_override=mb)
    fK.append(1 - gbk / g_law(gbk, a0f))
fK = np.array(fK)
medF = float(np.median(fl_g))
wF = "CONSISTENT" if abs(medF - 0.73) <= 0.2 else "DIFFERS"
P(f"\nRow F (case L): law f_DM(R_e) golden median {medF:.3f} (68% {np.percentile(fl_g, 16):.2f}-"
  f"{np.percentile(fl_g, 84):.2f}) vs paper 0.73 -> {wF}; paper-minus-law per galaxy median "
  f"{np.median(fp_g - fl_g):+.3f}; route K (paper's fitted M_bar) law f_DM median {np.median(fK):.3f}")
OUT["rowF"] = dict(median_law=medF, p16=float(np.percentile(fl_g, 16)), p84=float(np.percentile(fl_g, 84)),
                   word=wF, median_diff=float(np.median(fp_g - fl_g)), routeK_median=float(np.median(fK)))

# grid
OUT["cases"] = {}
P("\nRows (as published; then grid min / max over 288 configurations)")
for case in CASES:
    p0 = evaluate(PUB, a0f, case, gals)
    rs = {"P_R": [], "P_A": [], "P_Z": [], "s": [], "mean_r": []}
    extreme = {}
    for cfg in GRID:
        o = evaluate(cfg, a0f, case, pick(cfg["sample"]))
        for key in ("P_R", "P_A", "P_Z", "s", "mean_r"):
            rs[key].append(o[key])
        for key in ("P_R", "P_A"):
            if key + "_min" not in extreme or o[key] < extreme[key + "_min"][0]:
                extreme[key + "_min"] = (o[key], {k2: (v2 if not isinstance(v2, float) else round(v2, 3))
                                                  for k2, v2 in cfg.items()}, o["mean_r"], o["s"])
    wR = word(p0["P_R"], min(rs["P_R"]), max(rs["P_R"]))
    wA = word(p0["P_A"], min(rs["P_A"]), max(rs["P_A"]))
    if mut_bites is False:
        wA = "NO VERDICT (no power)"
    power_newton = p0["newton_P_R"] > 3
    if wR.startswith("STILL FAILS") or wA.startswith("STILL FAILS"):
        fr = ", FRAGILE" if ("FRAGILE" in wR or "FRAGILE" in wA) else ""
        head = "STILL FAILS" + fr
    elif wR.startswith("PASSES") and wA.startswith("PASSES"):
        head = ("PASSES" + (", FRAGILE" if ("FRAGILE" in wR or "FRAGILE" in wA) else "")) if power_newton \
            else "NO VERDICT (no power against Newton)"
    else:
        head = "NO VERDICT"
    # offset needed
    off2 = abs(p0["mean_r"]) - 2 * p0["sig_r"]
    rec = {k2: v2 for k2, v2 in p0.items() if not k2.startswith("_")}
    rec.update(P_R_min=min(rs["P_R"]), P_R_max=max(rs["P_R"]), P_A_min=min(rs["P_A"]), P_A_max=max(rs["P_A"]),
               s_min=min(rs["s"]), s_max=max(rs["s"]), mean_r_min=min(rs["mean_r"]), mean_r_max=max(rs["mean_r"]),
               word_R=wR, word_A=wA, headline=head, power_newton=bool(power_newton), offset_for_P2=off2,
               offset_for_P0=abs(p0["mean_r"]), extremes=extreme)
    OUT["cases"][case] = rec
    P(f"\n[{MODE} | case {case}] HEADLINE: {head}")
    P(f"  Row R: mean r = {p0['mean_r']:+.4f} +- {p0['sig_r']:.4f} dex (chi2 {p0['chi2_R']:.1f}/{p0['dof_R']}), "
      f"P_R0 {p0['P_R']:.2f}, min/max {min(rs['P_R']):.2f}/{max(rs['P_R']):.2f}, mean r range "
      f"{min(rs['mean_r']):+.3f}..{max(rs['mean_r']):+.3f} -> {wR}")
    P(f"  Row A: s = {p0['s']:+.3f} +- {p0['sig_s']:.3f} (A = {p0['A_fit']:.3e}; chi2 {p0['chi2_A']:.1f}, scale "
      f"{p0['scale_A']:.2f}); s_law {p0['s_law']:+.4f}; P_A0 {p0['P_A']:.2f}, min/max {min(rs['P_A']):.2f}/"
      f"{max(rs['P_A']):.2f}; s range {min(rs['s']):+.3f}..{max(rs['s']):+.3f} -> {wA}")
    P(f"  vs MUSE-DARK rise s_MD {p0['s_md']:+.3f}: P {p0['P_A_vs_md']:.2f}; separations: law vs const "
      f"{p0['sep_law_const']:.2f} sigma, MUSE-DARK vs law {p0['sep_md_law']:.2f} sigma")
    P(f"  Row Z (supporting): slope r vs z {p0['slope_Z']:+.3f} +- {p0['sig_Z']:.3f} (P {p0['P_Z']:.2f}); "
      f"P_Z grid {min(rs['P_Z']):.2f}/{max(rs['P_Z']):.2f}")
    P(f"  Newton twin: mean {p0['newton_mean']:+.3f} +- {p0['newton_sig']:.3f} (P_R {p0['newton_P_R']:.2f}), "
      f"slope vs z {p0['newton_slope']:+.3f} (P {p0['newton_P_Z']:.2f}); power vs Newton: {power_newton}")
    P(f"  const-a0 1.2e-10 MOND twin: mean {p0['mond12_mean']:+.3f} +- {p0['mond12_sig']:.3f} "
      f"(P_R {p0['mond12_P_R']:.2f})")
    P(f"  offset in log V to reach P_R 2: {off2:+.3f} dex; to 0: {abs(p0['mean_r']):.3f} dex")
    P(f"  min-P_R config: {extreme['P_R_min']}")
    P(f"  min-P_A config: {extreme['P_A_min']}")

# single-bracket table (case L)
P("\nSingle brackets (case L, one edge at a time; P_R / P_A / mean r / s):")
OUT["single"] = {}
for key, vals in (("dml", [-0.15, 0.15]), ("dimf", [0.24]), ("mmol", [0.0, 10 ** -0.3, 10 ** 0.3]), ("hi", [False]),
                  ("k", [0.0, 2.0]), ("sample", ["all"])):
    for v_ in vals:
        cfg = dict(PUB)
        cfg[key] = v_
        o = evaluate(cfg, a0f, "L", pick(cfg["sample"]))
        lab = f"{key}={v_ if not isinstance(v_, float) else round(v_, 3)}"
        OUT["single"][lab] = dict(P_R=o["P_R"], P_A=o["P_A"], mean_r=o["mean_r"], s=o["s"], sig_s=o["sig_s"])
        P(f"  {lab}: {o['P_R']:.2f} / {o['P_A']:.2f} / {o['mean_r']:+.3f} / {o['s']:+.3f} +- {o['sig_s']:.3f}")

# route K (reported)
z = np.array([r["z"] for r in gals])
R = np.array([r["R"] for r in gals])
gbk = np.array([baryons(r, r["R"], mbar_override=10 ** r["logmbar_fit"]) for r in gals])
vo = np.array([vc_obs(r, 1.2)[0] for r in gals])
sV = np.array([vc_obs(r, 1.2)[1] for r in gals])
rk = np.log10(vo / vlaw(gbk, R, a0f))
mK, eK, _, _ = wmean(rk, np.sqrt(sV ** 2 + 0.1 ** 2))
P(f"\nRoute K (paper's fitted M_bar; reported, not graded; sigma_M 0.1 dex in V): mean r {mK:+.3f} +- {eK:.3f} "
  f"(P {abs(mK) / eK:.2f})")
OUT["routeK"] = dict(mean_r=mK, sig=eK)

open(os.path.join(lane, f"msa1_{MODE}.out"), "w").write("\n".join(lines) + "\n")
json.dump(OUT, open(os.path.join(lane, f"msa1_{MODE}.json"), "w"), indent=1,
          default=lambda o: o.item() if hasattr(o, "item") else str(o))
print("\n".join(lines))

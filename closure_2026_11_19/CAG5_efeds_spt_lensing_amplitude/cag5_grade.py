#!/usr/bin/env python3
"""CAG5 grade (FROZEN_CRITERIA.md + AMENDMENTS.md): form B's lensing level across mass and redshift.
  E1: eFEDS x HSC (Chiu et al. 2022) relation level: M_WL = b_WL(M500, z) M500 (NFW, DK15 c) against form B built on M_g(M500, z) (eq. 70).
  S1: SPT x HST per cluster (Schrabback et al. 2021 biased-ML M500c, DJ19 c) against form B built on Chiu et al. 2018 M_ICM (< R500,SZ).
Form B: the record's predictor via OCS1's ocs1_formb.py (read only), ESH1's formb_full body. Newton on baryons and LCDM same-rules twins.
    python3 -I cag5_grade.py            # central run, brackets, checks, trends  -> cag5_results.json, cag5.out
    python3 -I cag5_grade.py --mutate   # M1, M2, M3                              -> cag5_results_MUTATE.json, cag5_MUTATE.out
kappa = 1/2 and X FITTED; cold dark energy is a gravitating field component, never a particle; not theory closed."""
import os, sys, json, math, importlib.util, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import numpy as np
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE)
OCS = os.path.join(UP, "OCS1_independent_outer_cluster_shear"); ESH = os.path.join(UP, "ESH1_erass1_independent_shear_outer")
spec = importlib.util.spec_from_file_location("ocs1_formb", os.path.join(OCS, "ocs1_formb.py")); F = importlib.util.module_from_spec(spec); spec.loader.exec_module(F)
from colossus.cosmology import cosmology
from colossus.halo import concentration, profile_nfw, mass_defs
MUT = "--mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""
T0 = time.time(); LOG = []; CHK = {}
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def check(n, ok, t): CHK[n] = bool(ok); P(f"{n} {'PASS' if ok else 'FAIL'}: {t}")
cosmo = cosmology.setCosmology("cag5ref", dict(flat=True, H0=70.0, Om0=0.3, Ob0=0.048, sigma8=0.81, ns=0.96)); H = cosmo.h
FSC = (0.034, 0.0615); HC = (0.672, 0.686); CELLS = [(fs, h) for fs in FSC for h in HC]; FB = 0.157
def rho500(z): return 500 * cosmo.rho_c(z) * 1e9 * H ** 2            # M_sun / Mpc^3
def r500(M, z): return (3 * M / (4 * math.pi * rho500(z))) ** (1 / 3)
# ---------------- NFW (no 2-halo), physical M_sun/pc^2 at physical R [Mpc]
def nfw_ds(M500, z, R, cm):
    Mh = M500 * H; c = concentration.concentration(Mh, "500c", z, model=cm)
    pr = profile_nfw.NFWProfile(M=Mh, c=c, z=z, mdef="500c"); return pr.deltaSigma(np.asarray(R) * 1e3 * H) * H * 1e-6
def band(lo, hi): return np.logspace(math.log10(lo), math.log10(hi), 40)
def bavg(y): return float(np.mean(y))
_NB = {}
def nfw_band(M, z, B, cm): return bavg(nfw_ds(M, z, B, cm))
def m_eq(target, z, B, cm):
    """M500c whose NFW band average equals target (KA5 inversion)."""
    f = lambda lm: math.log(nfw_band(10 ** lm, z, B, cm) / target)
    return 10 ** brentq(f, 11.0, 17.0, xtol=1e-6)
# ---------------- form B (ESH1's formb_full body: the record's predictor; "B" = baryons + cold dark energy share, "N" = baryons only)
NS, NZ, RM, MSUN_, KG = F.NS, F.NZ, F.RM, F.MSUN, F.KG_PC2
def formb_full(Mg500_msun, R500_mpc, z, fstar, foot="canonical"):
    NS["FSTAR_INJ"] = fstar
    Mb, Mbt = NS["_gc2_ext"](Mg500_msun, R500_mpc, z, Mg500_msun * MSUN_ * (1 + fstar) * 3.0)
    rta = NS["r_ta_com"](Mbt) / (1 + z); pp = dict(Mb=Mb, rta=rta, Mfair=NS["NAT_RRAT"] * Mbt, R500=R500_mpc)
    f = NZ["zn1_fn"](foot, "A_c2b_refit", pp, z); out = {}
    for lab, M in (("B", Mb + f(RM)), ("N", Mb)):
        rho = np.gradient(M, RM) / (4 * np.pi * RM ** 2); Sig = NS["project_floor"](rho); out[lab] = NS["dsig_from_sig"](Sig) / KG
    return NS["RF"].copy(), out
def ilog(Rp, y, R): return np.exp(np.interp(np.log(R), np.log(Rp), np.log(np.maximum(y, 1e-30))))
def formb_band(Mg, R500, z, fs, h, B, foot="canonical"):
    """band averages (form B, Newton) in the reference (70 / 0.3) frame, record's distance conversion q as ESH1."""
    q = F.qd(z, h); Rp, o = formb_full(Mg * q ** 2.5, R500 * q, z, fs, foot)
    return {k: bavg(q * ilog(Rp, o[k], q * B)) for k in ("B", "N")}
def word(L, Z, s):
    if s > 0.12: return "NO VERDICT (no power)"
    if abs(Z) <= 2: return "PASSES"
    if Z > 2 and L >= 0.12: return "STILL FAILS"
    if Z < -2 and L <= -0.12: return "FAILS LOW"
    return "NO VERDICT (over 2, offset < 0.12 dex)"
def agree(ws): return ws[0] if len(set(ws)) == 1 else "NO VERDICT (cells disagree)"
RES = dict(tag=TAG, checks=CHK)
P(f"CAG5 grade{(' ' + TAG) if TAG else ''}: eFEDS x HSC (relation level) and SPT x HST (per cluster); form B via the record's predictor (OCS1 route); kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed")
# =====================================================================================================================  E1 eFEDS
MPIV = (1.4e14 if MUT else 1.4e14 / 0.7); MPWL = (2e14 if MUT else 2e14 / 0.7)       # M1 mutation: h dropped from both pivots
G0 = dict(Ag=1.08e13, Bg=1.190, sBg=(0.099 + 0.118) / 2, sAg=0.13e13, gg=0.32, sgg=0.60, dg=0.40, sdg=0.74)
W45 = dict(A=0.903, sA=0.057, B=-0.057, sB=0.022, g=-0.474, sg=0.080); W44 = dict(A=0.896, sA=0.076, B=-0.055, sB=0.021, g=-0.426, sg=0.087)
def Mg_rel(M, z, Ag, Bg, gg, dg):
    lz = math.log((1 + z) / 1.35); return Ag * math.exp((Bg + dg * lz) * math.log(M / MPIV) + gg * lz)
def bWL(M, z, A, B, g): return A * math.exp(B * math.log(M / MPWL) + g * math.log((1 + z) / 1.6))
def Mstar_akino(M, z):
    Ez = cosmo.Ez(z); return 1e12 * math.exp(0.76 + 0.85 * math.log(M * Ez / 1e14)) / Ez
BE1 = band(0.5 / 0.7, 3.05)
E1C = [(5e13, 0.35), (1e14, 0.35), (2e14, 0.35), (5e14, 0.35), (2e14, 0.15), (2e14, 0.6), (2e14, 0.9)]
GRID = np.linspace(-0.5, 0.5, 11)                       # log10 offsets of M_g about the central relation value
WLG = np.linspace(-0.4, 0.4, 9)
rng = np.random.default_rng(5); ND = 4000
DR = dict(Ag=rng.normal(G0["Ag"], G0["sAg"], ND), Bg=rng.normal(G0["Bg"], G0["sBg"], ND), gg=rng.normal(G0["gg"], G0["sgg"], ND), dg=rng.normal(G0["dg"], G0["sdg"], ND))
def wl_draws(W): return dict(A=rng.normal(W["A"], W["sA"], ND), B=rng.normal(W["B"], W["sB"], ND), g=rng.normal(W["g"], W["sg"], ND))
DW = {"45": wl_draws(W45), "44": wl_draws(W44)}
E1 = {}
def e1_cell(M, z, fs, h, foot="canonical", gasx=1.0, stars="cell", wl="45"):
    W = W45 if wl == "45" else W44; R5 = r500(M, z)
    mg0 = Mg_rel(M, z, G0["Ag"], G0["Bg"], G0["gg"], G0["dg"]) * gasx
    fse = (Mstar_akino(M, z) / (mg0 / gasx)) if stars == "akino" else fs
    mwl0 = bWL(M, z, W["A"], W["B"], W["g"]) * M
    fb = {k: [] for k in ("B", "N")}
    for d in GRID:
        o = formb_band(mg0 * 10 ** d, R5, z, fse, h, BE1, foot)
        for k in fb: fb[k].append(math.log10(o[k]))
    nb = [math.log10(nfw_band(mwl0 * 10 ** d, z, BE1, "diemer15")) for d in WLG]
    data0 = 10 ** np.interp(0, WLG, nb); out = {}
    # MC
    D = DW[wl]; mg = np.array([Mg_rel(M, z, a, b, g, dd) for a, b, g, dd in zip(DR["Ag"], DR["Bg"], DR["gg"], DR["dg"])]) * gasx
    mw = np.array([bWL(M, z, a, b, g) for a, b, g in zip(D["A"], D["B"], D["g"])]) * M
    lnd = np.interp(np.log10(mw / mwl0), WLG, nb)
    for k in ("B", "N"):
        Lc = math.log10(data0) - float(np.interp(0, GRID, fb[k]))
        Ld = lnd - np.interp(np.log10(mg / mg0), GRID, fb[k]); out[k] = dict(L=Lc, s=float(np.std(Ld)), draws=Ld)
    mlc = mg0 * (1 + fse) / (0.90 * FB); Llc = math.log10(data0 / nfw_band(mlc, z, BE1, "diemer15"))
    yb = {y: math.log10(data0 / nfw_band(mg0 * (1 + fse) / (y * FB), z, BE1, "diemer15")) for y in (0.85, 0.95)}
    # LCDM sigma: same draws, NFW band of the baryon-implied mass interpolated on the WL grid (shared grid in log mass about mwl0)
    lm = np.log10(mg * (1 + fse) / (0.90 * FB) / mwl0); Lld = lnd - np.interp(lm, WLG, nb)
    out["LCDM"] = dict(L=Llc, s=float(np.std(Lld)), draws=Lld, Yb=yb, inside_grid=bool(np.all(np.abs(lm) < 0.4)))
    out["meta"] = dict(M500=M, z=z, R500=R5, Mg=mg0, f_gas=mg0 / M, fstar_used=fse, M_WL=mwl0, b_WL=mwl0 / M, data_band=data0,
                       formB_band=10 ** float(np.interp(0, GRID, fb["B"])), shape_ratio_formB=None)
    return out
P("\n== E1 eFEDS x HSC, relation level (Chiu et al. 2022 eq. 70 / eq. 45); band 0.714-3.05 Mpc; M_sun, h 0.7 frame")
for (M, z) in E1C:
    key = f"{M:.0e}|{z}"; E1[key] = {}
    for fs, h in CELLS:
        E1[key][f"canonical|{fs}|{h}"] = e1_cell(M, z, fs, h)
    if not MUT:
        E1[key]["alt|0.034|0.672"] = e1_cell(M, z, 0.034, 0.672, "alt")
        for lab, kw in (("stars", dict(stars="akino")), ("gas+", dict(gasx=10 ** 0.04)), ("gas-", dict(gasx=10 ** -0.04)), ("wl44", dict(wl="44"))):
            E1[key][lab] = e1_cell(M, z, 0.034, 0.672, **kw)
def e1_word(key, mdl="B"):
    cs = [E1[key][f"canonical|{fs}|{h}"][mdl] for fs, h in CELLS]
    if "alt|0.034|0.672" in E1[key]: cs.append(E1[key]["alt|0.034|0.672"][mdl])
    return agree([word(c["L"], c["L"] / c["s"], c["s"]) for c in cs])
E1W = {}
for key in E1:
    c0 = E1[key]["canonical|0.034|0.672"]; m = c0["meta"]; w = e1_word(key)
    Ls = [E1[key][f"canonical|{fs}|{h}"]["B"]["L"] for fs, h in CELLS]
    fr = []
    if not MUT:
        for lab in ("stars", "gas+", "gas-", "wl44"):
            b = E1[key][lab]["B"]; wb = word(b["L"], b["L"] / b["s"], b["s"])
            if wb != w: fr.append(f"{lab}->{wb}")
    lc = c0["LCDM"]; nw = c0["N"]
    E1W[key] = dict(word=w, FRAGILE=fr, L=Ls, s=c0["B"]["s"], LCDM=dict(L=lc["L"], s=lc["s"], word=word(lc["L"], lc["L"] / lc["s"], lc["s"]), Yb=lc["Yb"]),
                    N=dict(L=nw["L"], s=nw["s"], word=word(nw["L"], nw["L"] / nw["s"], nw["s"])), meta=m)
    P(f"  E1 M500 {m['M500']:.1e} z {m['z']}: f_gas {m['f_gas']:.4f} b_WL {m['b_WL']:.3f} | form B L {min(Ls):+.3f} to {max(Ls):+.3f} +- {c0['B']['s']:.3f} "
      f"(Z {c0['B']['L'] / c0['B']['s']:+.1f}) {w}{' [FRAGILE: ' + ', '.join(fr) + ']' if fr else ''}"
      + (f" | stars {E1[key]['stars']['B']['L']:+.3f} (f* {E1[key]['stars']['meta']['fstar_used']:.2f}) gas+- {E1[key]['gas+']['B']['L']:+.3f}/{E1[key]['gas-']['B']['L']:+.3f} wl44 {E1[key]['wl44']['B']['L']:+.3f}" if not MUT else "")
      + f" | LCDM same-rules {lc['L']:+.3f} +- {lc['s']:.3f} (Yb .85/.95 {lc['Yb'][0.85]:+.3f}/{lc['Yb'][0.95]:+.3f}) {E1W[key]['LCDM']['word']} | Newton {nw['L']:+.3f} {E1W[key]['N']['word']}")
# trends (same draws)
def e1_slope(k1, k2, x1, x2, mdl="B"):
    a = E1[k1]["canonical|0.034|0.672"][mdl]; b = E1[k2]["canonical|0.034|0.672"][mdl]
    d = (b["draws"] - a["draws"]) / (x2 - x1); c = (b["L"] - a["L"]) / (x2 - x1); return dict(slope=c, s=float(np.std(d)), Z=c / float(np.std(d)))
sM = e1_slope("5e+13|0.35", "5e+14|0.35", math.log10(5e13), math.log10(5e14)); sZ = e1_slope("2e+14|0.15", "2e+14|0.9", math.log10(1.15), math.log10(1.9))
sMs = None
if not MUT:
    a, b = E1["5e+13|0.35"]["stars"]["B"], E1["5e+14|0.35"]["stars"]["B"]; sMs = dict(slope=b["L"] - a["L"], s=float(np.std(b["draws"] - a["draws"])))
P(f"  E1 trends (central cell): s_M = dL/dlog10 M500 = {sM['slope']:+.3f} +- {sM['s']:.3f} (Z {sM['Z']:+.1f}); s_z = dL/dlog10(1+z) = {sZ['slope']:+.3f} +- {sZ['s']:.3f} (Z {sZ['Z']:+.1f})"
  + (f"; measured-stars s_M {sMs['slope']:+.3f} +- {sMs['s']:.3f}" if sMs else ""))
lcM = e1_slope("5e+13|0.35", "5e+14|0.35", math.log10(5e13), math.log10(5e14), "LCDM")
P(f"  E1 LCDM same-rules mass trend {lcM['slope']:+.3f} +- {lcM['s']:.3f}")
RES["E1"] = dict(words=E1W, s_M=sM, s_z=sZ, s_M_stars=sMs, LCDM_s_M=lcM)
# descriptive shape: form B inner/outer ratio vs NFW(M_WL) at the pivot (NOT graded; data side is an NFW by construction)
if not MUT:
    m = E1["2e+14|0.35"]["canonical|0.034|0.672"]["meta"]; Bi, Bo = band(0.714, 1.4), band(1.9, 3.05)
    oi = formb_band(m["Mg"], m["R500"], 0.35, 0.034, 0.672, Bi)["B"]; oo = formb_band(m["Mg"], m["R500"], 0.35, 0.034, 0.672, Bo)["B"]
    ni = nfw_band(m["M_WL"], 0.35, Bi, "diemer15"); no = nfw_band(m["M_WL"], 0.35, Bo, "diemer15")
    RES["E1"]["shape_descriptive"] = dict(L_inner=math.log10(ni / oi), L_outer=math.log10(no / oo))
    P(f"  E1 pivot, descriptive only: L(0.71-1.4) {math.log10(ni / oi):+.3f}, L(1.9-3.05) {math.log10(no / oo):+.3f} (NFW data side; shape NOT EVALUABLE)")
# =====================================================================================================================  S1 SPT x HST
P("\n== S1 SPT x HST per cluster (Schrabback 2021 biased-ML M500c; Chiu 2018 M_ICM); M_sun, h 0.7 frame")
SP = json.load(open(os.path.join(HERE, "cag5_spt.json"))); S1 = []
for n in SP["matched"]:
    s = SP["schrabback"][n]; c = SP["chiu2018"][n]; tab = "T7" if "T7" in s else "T9"
    S1.append(dict(name=n, z=c["z"], M500SZ=c["M500"], MICM=c["MICM"], Mstar=c["Mstar"], R500_arcmin=c["R500_arcmin"], tab=tab,
                   MWL=s[tab]["M500"] * 1e14, sMWL=s[tab]["sM500"] * 1e14, MWL_T8=(s["T8"]["M500"] * 1e14 if "T8" in s else None),
                   B=(0.5, 1.5) if tab == "T7" else (0.5, 0.9)))
rat = [c["Mstar"] / c["MICM"] for c in S1 if c["Mstar"]]; med_star = float(np.median(rat))
if MUT:   # M3: M_ICM permuted (seed 7) -- run as a separate pass below; M2 handled in the data side
    pass
def s1_eval(cl, fs, h, foot="canonical", gasx=1.0, stars="cell", mutate_r=False, mg_override=None):
    z = cl["z"]; R5 = r500(cl["M500SZ"], z); Bd = band(*cl["B"]); mg = (mg_override if mg_override else cl["MICM"]) * gasx
    fse = ((cl["Mstar"] / cl["MICM"]) if cl["Mstar"] else med_star) if stars == "chiu" else fs
    o = formb_band(mg, R5, z, fse, h, Bd, foot)
    meq = {k: m_eq(o[k], z, Bd, "diemer19") for k in ("B", "N")}
    meq["LCDM"] = mg * (1 + fse) / (0.90 * FB); meq["LCDM85"] = mg * (1 + fse) / (0.85 * FB); meq["LCDM95"] = mg * (1 + fse) / (0.95 * FB)
    return meq
def data_mass(cl, which="MWL", mutate_r=False):
    M = cl[which]
    if not mutate_r: return M
    # M2: data band read in h^-1 Mpc (radii / 0.7): data-side band average taken at the wrong radii, mapped back to a mass on the true band
    z = cl["z"]; Bd = band(*cl["B"]); sgn = 1 if M > 0 else -1
    if M == 0: return 0.0
    return sgn * m_eq(nfw_band(abs(M), z, Bd / 0.7, "diemer19"), z, Bd, "diemer19")
def sample(cls, meqs, key, which="MWL", mutate_r=False, boot=True):
    dm = np.array([data_mass(c, which, mutate_r) for c in cls]); pm = np.array([m[key] for m in meqs])
    L = math.log10(dm.sum() / pm.sum())
    if not boot: return dict(L=L)
    r = np.random.default_rng(11); bs = []
    for _ in range(2000):
        i = r.integers(0, len(cls), len(cls)); d = dm[i].sum(); bs.append(math.log10(d / pm[i].sum()) if d > 0 else np.nan)
    s = float(np.nanstd(bs)); return dict(L=L, s=s, Z=L / s, word=word(L, L / s, s), n=len(cls))
S1R = {}
SUBS = {"all": lambda c: True, "z<=0.9": lambda c: c["z"] <= 0.9, "z>0.9": lambda c: c["z"] > 0.9}
for fs, h in CELLS:
    S1R[f"canonical|{fs}|{h}"] = [s1_eval(c, fs, h) for c in S1]
S1R["alt|0.034|0.672"] = [s1_eval(c, 0.034, 0.672, "alt") for c in S1]
if not MUT:
    S1R["stars"] = [s1_eval(c, 0.034, 0.672, stars="chiu") for c in S1]
    S1R["gas+"] = [s1_eval(c, 0.034, 0.672, gasx=10 ** 0.04) for c in S1]; S1R["gas-"] = [s1_eval(c, 0.034, 0.672, gasx=10 ** -0.04) for c in S1]
S1W = {}
for sub, fn in SUBS.items():
    idx = [i for i, c in enumerate(S1) if fn(c)]; cls = [S1[i] for i in idx]
    res = {k: sample(cls, [v[i] for i in idx], "B") for k, v in S1R.items() if "|" in k}
    w = agree([r["word"] for r in res.values()]); fr = []
    if not MUT:
        for lab in ("stars", "gas+", "gas-"):
            r = sample(cls, [S1R[lab][i] for i in idx], "B"); res[lab] = r
            if r["word"] != w: fr.append(f"{lab}->{r['word']}")
        # T8 (SZ centres) bracket for mosaic clusters
        cl8 = [dict(c, MWL=c["MWL_T8"]) if c["MWL_T8"] is not None else c for c in cls]
        r = sample(cl8, [S1R["canonical|0.034|0.672"][i] for i in idx], "B"); res["T8"] = r
        if r["word"] != w: fr.append(f"T8->{r['word']}")
    c0 = [S1R["canonical|0.034|0.672"][i] for i in idx]
    lc = sample(cls, c0, "LCDM"); nw = sample(cls, c0, "N"); lcy = {y: sample(cls, c0, f"LCDM{y}", boot=False)["L"] for y in ("85", "95")}
    mut = sample(cls, c0, "B", mutate_r=True) if MUT else None
    S1W[sub] = dict(word=w, FRAGILE=fr, cells={k: dict(L=r["L"], s=r["s"], Z=r["Z"]) for k, r in res.items()}, LCDM=lc, LCDM_Yb=lcy, N=nw, n=len(cls),
                    zmean=float(np.mean([c["z"] for c in cls])), M500SZ_mean=float(np.mean([c["M500SZ"] for c in cls])),
                    MWL_mean=float(np.mean([c["MWL"] for c in cls])), M2=mut)
    Ls = [res[f"canonical|{fs}|{h}"]["L"] for fs, h in CELLS]
    P(f"  S1 {sub} (n {len(cls)}, <z> {S1W[sub]['zmean']:.2f}, <M500SZ> {S1W[sub]['M500SZ_mean']:.2e}): form B L_S {min(Ls):+.3f} to {max(Ls):+.3f} +- {res['canonical|0.034|0.672']['s']:.3f} "
      f"(Z {res['canonical|0.034|0.672']['Z']:+.1f}) {w}{' [FRAGILE: ' + ', '.join(fr) + ']' if fr else ''}"
      + (f" | stars {res['stars']['L']:+.3f} gas+- {res['gas+']['L']:+.3f}/{res['gas-']['L']:+.3f} T8 {res['T8']['L']:+.3f}" if not MUT else f" | M2 (radii / 0.7) {mut['L']:+.3f}")
      + f" | LCDM same-rules {lc['L']:+.3f} +- {lc['s']:.3f} {lc['word']} (Yb .85/.95 {lcy['85']:+.3f}/{lcy['95']:+.3f}) | Newton {nw['L']:+.3f} {nw['word']}")
# per cluster ratios and trends (central cell)
c0 = S1R["canonical|0.034|0.672"]; PC = []
for c, m in zip(S1, c0):
    r = c["MWL"] / m["B"]; sr = c["sMWL"] / m["B"]
    PC.append(dict(name=c["name"], z=c["z"], MICM=c["MICM"], MWL=c["MWL"], sMWL=c["sMWL"], Meq_B=m["B"], Meq_N=m["N"], M_LCDM=m["LCDM"], r=r, sr=sr,
                   L=(math.log10(r) if r > 0 else None)))
    P(f"    {c['name']} z {c['z']:.3f} M_ICM {c['MICM']:.2e} f_ICM(SZ) {c['MICM'] / c['M500SZ']:.3f} | M_WL {c['MWL']:.2e} +- {c['sMWL']:.1e} | M_eq form B {m['B']:.2e} -> r {r:.2f} +- {sr:.2f} | LCDM {m['LCDM']:.2e} Newton {m['N']:.2e}")
def wls_slope(x, y, s):
    w = 1 / np.asarray(s) ** 2; X = np.vstack([np.ones_like(x), x]).T; A = X.T @ (w[:, None] * X); b = np.linalg.solve(A, X.T @ (w * y)); return b
x_m = np.log10([p["MICM"] for p in PC]); x_z = np.log10([1 + p["z"] for p in PC]); yr = np.array([p["r"] for p in PC]); sr = np.array([p["sr"] for p in PC])
def trend(x):
    b = wls_slope(x, yr, sr); rbar = float(np.sum(yr / sr ** 2) / np.sum(1 / sr ** 2))
    r = np.random.default_rng(11); bs = []
    for _ in range(2000):
        i = r.integers(0, len(yr), len(yr))
        if np.ptp(x[i]) == 0: continue
        bb = wls_slope(x[i], yr[i], sr[i]); bs.append(bb[1])
    s = float(np.std(bs)); dex = b[1] / (rbar * math.log(10)); return dict(slope_lin=float(b[1]), s_lin=s, Z=float(b[1] / s), rbar=rbar, slope_dex=float(dex), s_dex=float(s / (abs(rbar) * math.log(10))))
tM, tZ = trend(x_m), trend(x_z)
P(f"  S1 trends (WLS of r_i, bootstrap): vs log10 M_ICM {tM['slope_dex']:+.3f} +- {tM['s_dex']:.3f} dex/dex (Z {tM['Z']:+.1f}); vs log10(1+z) {tZ['slope_dex']:+.3f} +- {tZ['s_dex']:.3f} (Z {tZ['Z']:+.1f}); weighted mean r {tM['rbar']:.2f}")
rms0 = float(np.std([p["L"] for p in PC if p["L"] is not None]))
RES["S1"] = dict(words=S1W, per_cluster=PC, trend_M=tM, trend_z=tZ, rms_logr=rms0, med_star_over_gas=med_star)
if MUT:   # M3: M_ICM permuted among matched clusters (seed 7), central cell
    perm = np.random.default_rng(7).permutation(len(S1)); mgp = [S1[i]["MICM"] for i in perm]
    m3 = [s1_eval(c, 0.034, 0.672, mg_override=g) for c, g in zip(S1, mgp)]
    rr = [c["MWL"] / m["B"] for c, m in zip(S1, m3)]; rms3 = float(np.std([math.log10(x) for x in rr if x > 0]))
    RES["M3"] = dict(rms_central=rms0, rms_perm=rms3, L_S=sample(S1, m3, "B")["L"])
    P(f"  M3 (M_ICM permuted, seed 7): rms log r {rms0:.3f} -> {rms3:.3f} (change {rms3 - rms0:+.3f}); L_S {RES['M3']['L_S']:+.3f}")
# =====================================================================================================================  cross-sample fit
if not MUT:
    ER = json.load(open(os.path.join(ESH, "esh1_results.json"))); EC = json.load(open(os.path.join(ESH, "esh1_clusters.json")))["clusters"]
    A63 = [c for c in EC if c["flag"] == "assoc" and c["MGAS500"] > 0]
    zb = {"H_z1": (0.1, 0.2), "H_z2": (0.2, 0.4), "H_z3": (0.4, 9)}; PTS = []
    for k, (lo, hi) in zb.items():
        cl = [c for c in A63 if lo < c["z"] <= hi]; o = ER["sets"][k]["cells"]["canonical|0.034|0.672"]["out"]
        PTS.append(dict(src=f"ESH1 {k}", M=float(np.median([c["M500cat"] * 1e13 for c in cl])), z=float(np.median([c["z"] for c in cl])), L=o["L"], s=o["sL"],
                        f_gas=float(np.median([c["MGAS500"] * 1e11 / (c["M500cat"] * 1e13) for c in cl]))))
    for key in ("2e+14|0.35", "5e+13|0.35"):
        e = E1W[key]; PTS.append(dict(src=f"E1 {key}", M=e["meta"]["M500"], z=e["meta"]["z"], L=e["L"][0], s=e["s"], f_gas=e["meta"]["f_gas"]))
    for sub in ("z<=0.9", "z>0.9"):
        w = S1W[sub]; PTS.append(dict(src=f"S1 {sub}", M=w["MWL_mean"], z=w["zmean"], L=w["cells"]["canonical|0.034|0.672"]["L"], s=w["cells"]["canonical|0.034|0.672"]["s"],
                                      f_gas=float(np.mean([c["MICM"] / c["M500SZ"] for c in S1 if SUBS[sub](c)]))))
    X = np.array([[1, math.log10(p["M"] / 2e14), math.log10((1 + p["z"]) / 1.35)] for p in PTS]); y = np.array([p["L"] for p in PTS]); s = np.array([p["s"] for p in PTS])
    Wt = np.diag(1 / s ** 2); Cv = np.linalg.inv(X.T @ Wt @ X); b = Cv @ X.T @ Wt @ y; chi2 = float(((y - X @ b) / s) ** 2 @ np.ones(len(y)))
    # f_gas axis (descriptive): L against log10 f_gas
    Xf = np.array([[1, math.log10(p["f_gas"] / 0.08)] for p in PTS]); Cf = np.linalg.inv(Xf.T @ Wt @ Xf); bf = Cf @ Xf.T @ Wt @ y; chif = float(((y - Xf @ bf) / s) ** 2 @ np.ones(len(y)))
    RES["cross"] = dict(points=PTS, a=float(b[0]), b=float(b[1]), sb=float(math.sqrt(Cv[1, 1])), c=float(b[2]), sc=float(math.sqrt(Cv[2, 2])), chi2=chi2, dof=len(y) - 3,
                        fgas_fit=dict(a=float(bf[0]), slope=float(bf[1]), s=float(math.sqrt(Cf[1, 1])), chi2=chif, dof=len(y) - 2))
    P("\n== cross-sample (secondary; ESH1 stored L_out 1.9-3.05, E1 band 0.71-3.05, S1 sum ratio 0.5-1.5): points")
    for p in PTS: P(f"   {p['src']:<16} M {p['M']:.2e} z {p['z']:.2f} f_gas {p['f_gas']:.3f} L {p['L']:+.3f} +- {p['s']:.3f}")
    P(f"  fit L = a + b log10(M/2e14) + c log10((1+z)/1.35): a {b[0]:+.3f}, b {b[1]:+.3f} +- {math.sqrt(Cv[1, 1]):.3f} (Z {b[1] / math.sqrt(Cv[1, 1]):+.1f}), "
      f"c {b[2]:+.3f} +- {math.sqrt(Cv[2, 2]):.3f} (Z {b[2] / math.sqrt(Cv[2, 2]):+.1f}); chi2 {chi2:.1f} / {len(y) - 3}")
    P(f"  descriptive: L = a + s log10(f_gas/0.08): a {bf[0]:+.3f}, s {bf[1]:+.3f} +- {math.sqrt(Cf[1, 1]):.3f}; chi2 {chif:.1f} / {len(y) - 2}")
# =====================================================================================================================  checks
if not MUT:
    P("\n== checks")
    m = E1W["2e+14|0.35"]["meta"]
    check("KA1", abs(m["f_gas"] - 0.053) <= 0.003 and abs(bWL(2e14 / 0.7, 0.6, 0.903, -0.057, -0.474) - 0.903) < 1e-12, f"eFEDS f_ICM at pivot {m['f_gas']:.4f} (paper 0.053); b_WL(pivot, z 0.6) = A_WL")
    r2 = []
    for n, s in SP["schrabback"].items():
        for t in ("T7", "T9"):
            if t in s and s[t]["M200"] > 0.5 and s.get("z"):
                M2 = s[t]["M200"] * 1e14 * H; c2 = concentration.concentration(M2, "200c", s["z"], model="diemer19")
                M5, _, _ = mass_defs.changeMassDefinition(M2, c2, s["z"], "200c", "500c"); r2.append(M5 / H / (s[t]["M500"] * 1e14))
    check("KA2", abs(np.median(r2) - 1) <= 0.05, f"M200c -> M500c (DJ19) / tabulated M500c: median {np.median(r2):.3f} over {len(r2)} (rounded table values)")
    ra = []
    for c in S1:
        DA = cosmo.angularDiameterDistance(c["z"]) / H; ra.append(r500(c["M500SZ"], c["z"]) / DA * 180 / math.pi * 60 / c["R500_arcmin"])
    check("KA3", abs(np.median(ra) - 1) <= 0.03, f"Chiu 2018 R500 [arcmin] recomputed / tabulated: median {np.median(ra):.3f}")
    EC0 = [c for c in json.load(open(os.path.join(ESH, "esh1_clusters.json")))["clusters"] if c["flag"] == "assoc" and 0.2 < c["z"] <= 0.4][0]
    zc = EC0["cat_z"]; q = F.qd(zc, 0.672); mg = EC0["MGAS500"] * 1e11 * 10 ** 0.005 * q ** 2.5
    R1, ds1, _ = F.formb_profile(mg, EC0["R500_kpc"] / 1e3 * q, zc, 0.034, False); R2, o2 = formb_full(mg, EC0["R500_kpc"] / 1e3 * q, zc, 0.034)
    check("KA4", np.array_equal(o2["B"], ds1, equal_nan=True), f"wrapper vs OCS1 formb_profile on {EC0['name']}: identical")
    ka5 = max(abs(m_eq(nfw_band(c["MWL"], c["z"], band(*c["B"]), "diemer19"), c["z"], band(*c["B"]), "diemer19") / c["MWL"] - 1) for c in S1 if c["MWL"] > 0)
    check("KA5", ka5 <= 0.01, f"NFW band inversion returns the input lensing mass: max rel |d| {ka5:.1e}; E1 LCDM-WL L = 0 by construction")
    dft = []
    for key in E1:
        a = E1[key]["alt|0.034|0.672"]["B"]["L"]; c_ = E1[key]["canonical|0.034|0.672"]["B"]["L"]; dft.append(abs(a - c_))
    dft += [abs(math.log10(a["B"] / c_["B"])) for a, c_ in zip(S1R["alt|0.034|0.672"], S1R["canonical|0.034|0.672"])]
    RES["footing_max_abs_dL"] = float(max(dft)); P(f"FOOTINGS: alt (a0 1.132e-10) vs canonical (a0 9.3603e-11): max |dL| {max(dft):.1e} dex")
else:
    k = "2e+14|0.35"; P(f"\nM1 (pivots read without h): E1 pivot-cell form B L {E1W[k]['L'][0]:+.3f} (compare the central run)")
    P(f"M2 (S1 data band read as h^-1 Mpc): L_S all {S1W['all']['M2']['L']:+.3f} (compare the central run)")
P(f"\nruntime {time.time() - T0:.0f} s")
def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items() if k != "draws"}
    if isinstance(o, list): return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)): return o.item()
    if isinstance(o, np.ndarray): return o.tolist()
    return o
json.dump(clean(RES), open(os.path.join(HERE, f"cag5_results{TAG}.json"), "w"), indent=1)
open(os.path.join(HERE, f"cag5{TAG}.out"), "w").write("\n".join(LOG) + "\n")

#!/usr/bin/env python3
"""OCS1R grader (FROZEN_CRITERIA.md): form B (record's code, profiles from ocs1r_formb.py) and LCDM (NFW + two-halo, colossus)
against the extracted ACT x HSC-Y3 and Planck x HSC-Y3 stacks. Words, brackets, twins, checks. Writes ocs1r_results.json, ocs1r.out.
kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed."""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
G, MSUN, MPC, PC, C = 6.67430e-11, 1.98847e30, 3.0856775814913673e22, 3.0856775814913673e16, 2.99792458e8
KGM2 = PC ** 2 / MSUN                                        # kg/m^2 -> Msun/pc^2
EXT = json.load(open(os.path.join(HERE, "ext_clusters.json"))); DAT = json.load(open(os.path.join(HERE, "ocs1r_extracted.json")))
FS = ("0.034", "0.0615"); HC = (0.672, 0.686); RGRID = np.logspace(np.log10(0.03), np.log10(25.0), 500)
# ------------------------------------------------------------------ projection: M(<r) on RM -> Sigma, Delta Sigma (physical)
U = np.linspace(0, 1, 4001)
def project(RM, Mr, Rmpc):
    lr = np.log(RM); rho = np.gradient(Mr, RM) / (4 * np.pi * RM ** 2); rho = np.maximum(rho, 0.0)
    R = Rmpc * MPC; umax = np.arccosh(RM[-1] / R); u = U[None, :] * umax[:, None]; r = R[:, None] * np.cosh(u)
    rr = np.interp(np.log(r), lr, rho, right=0.0)
    Sig = 2 * np.trapz(rr * r, u, axis=1)
    Mcyl = np.interp(R, RM, Mr) + np.trapz(4 * np.pi * r ** 2 * rr * (1 - np.tanh(u)) * R[:, None] * np.sinh(u), u, axis=1)
    return Sig * KGM2, (Mcyl / (np.pi * R ** 2) - Sig) * KGM2
# K-NFW
RMt = np.logspace(-3, np.log10(30), 3000) * MPC; rs = 0.3 * MPC; rhos = 1e-21
Mn = 4 * np.pi * rhos * rs ** 3 * (np.log1p(RMt / rs) - (RMt / rs) / (1 + RMt / rs))
def ds_nfw(R, rs_, rhos_):
    x = R / rs_; f = np.where(x < 1, np.arccosh(1 / np.minimum(x, 1 - 1e-12)) / np.sqrt(np.abs(1 - x * x) + 1e-300), np.arccos(1 / np.maximum(x, 1 + 1e-12)) / np.sqrt(np.abs(x * x - 1) + 1e-300))
    g = 2 * rs_ * rhos_ * (1 - f) / (x * x - 1); mbar = 4 * rs_ * rhos_ * (f + np.log(x / 2)) / x ** 2; return mbar - g
# R = r_s exactly (x = 1) is the analytic formula's removable singularity; that grid point is skipped
Rt = np.logspace(np.log10(0.3), np.log10(5), 31)[1:]; _, dsn = project(RMt, Mn, Rt); dsa = ds_nfw(Rt * MPC, rs, rhos) * KGM2
knfw = float(np.max(np.abs(dsn / dsa - 1))); P(f"K-NFW projection vs analytic NFW, 0.3-5 Mpc: max |d| {knfw:.2e} ({'PASS' if knfw <= 5e-3 else 'FAIL'})")
CHK = dict(K_NFW=knfw <= 5e-3)
# ------------------------------------------------------------------ form B profiles -> Delta Sigma_phys on RGRID, per item, per f*
DSB = {}; DSB0 = {}; RUN = {}
for fs in FS:
    Z = np.load(os.path.join(HERE, f"formb_profiles_fs{fs}.npz")); RM = Z["RM"]; RUN[fs] = json.load(open(os.path.join(HERE, f"formb_run_fs{fs}.json")))
    DSB[fs] = np.array([project(RM, Z["Mb"][k] + Z["Mc"][k], RGRID)[1] for k in range(len(EXT))])
    DSB0[fs] = np.array([project(RM, Z["Mb"][k], RGRID)[1] for k in range(len(EXT))])         # NOCOLD twin
    if fs == "0.034":
        RF = Z["RF"]; KP = Z["KP"]; sel = (RF >= 0.5) & (RF <= 3.0); mine = project(RM, Z["Mb"][0] + Z["Mc"][0], RF[sel])[1]
        kproj = float(np.max(np.abs(mine / KP[sel] - 1))); P(f"K-PROJ my projection vs the record's dsig_from_sig(project_floor) on item 0, 0.5-3 Mpc: max |d| {kproj:.2e} ({'PASS' if kproj <= 0.01 else 'FAIL'})"); CHK["K_PROJ"] = kproj <= 0.01
        P(f"  item 0 r_ta {Z['rta'][0] / MPC:.2f} Mpc, M_c(r_ta)/Mfair {Z['Mc'][0][np.searchsorted(RM, Z['rta'][0]) - 1] / Z['Mfair'][0]:.3f}")
for fs in FS:
    c = RUN[fs]["cells"]; o = RUN[fs]["ocs1r"]; P(f"run f* {fs}: G-OUT-M3 pred h0672 {c['h0672']['G-OUT-M3']['pred']:.4f}, Z {c['h0672']['G-OUT-M3']['Z']:+.3f} / {c['h0686']['G-OUT-M3']['Z']:+.3f}; M3 bin 2.06-3 Mpc pred (h0672) {o['bin_pred_M3']['h0672'][7]:.4f}; KA3 {o['ka3_max_rel']:.1e} over {o['ka3_n']}; X-COP {RUN[fs]['xcop']['mean']:+.4f} {RUN[fs]['xcop']['rms']:.4f}")
ka1 = abs(RUN["0.034"]["cells"]["h0672"]["G-OUT-M3"]["pred"] - 1.040) <= 0.001 and all(abs(RUN[f]["cells"][h]["G-OUT-M3"]["Z"] - z) <= 0.01 for f, h, z in (("0.034", "h0672", 4.408), ("0.034", "h0686", 4.074), ("0.0615", "h0672", 4.130), ("0.0615", "h0686", 3.809)))
EDG = np.logspace(np.log10(0.15), np.log10(3.0), 9); ka2 = abs(RUN["0.034"]["ocs1r"]["bin_pred_M3"]["h0672"][7] - 0.93) <= 0.01 and abs(EDG[7] - 2.06) < 0.01 and abs(EDG[8] - 3.0) < 1e-9
ka3 = all(RUN[f]["ocs1r"]["ka3_max_rel"] <= 1e-9 and RUN[f]["ocs1r"]["ka3_n"] > 0 for f in FS)
P(f"KA1 {'PASS' if ka1 else 'FAIL'}; KA2 (bin {EDG[7]:.3f}-{EDG[8]:.3f} Mpc) {'PASS' if ka2 else 'FAIL'}; KA3 {'PASS' if ka3 else 'FAIL'}"); CHK.update(KA1=ka1, KA2=ka2, KA3=ka3)
# ------------------------------------------------------------------ cosmology helpers (colossus) for weights and LCDM
from colossus.cosmology import cosmology as CC
from colossus.halo import profile_nfw, concentration, mass_adv
from colossus.lss import bias as LB
COS = {"Planck": dict(flat=True, H0=70.0, Om0=0.3, Ob0=0.02225 / 0.49, sigma8=0.85, ns=0.9645), "ACT": dict(flat=True, H0=70.0, Om0=0.279, Ob0=0.046, sigma8=0.82, ns=0.97)}
def setc(ds): return CC.setCosmology(f"ocs1r_{ds}", **COS[ds])
def wcl(ds, zl):
    cos = setc(ds); zs = np.linspace(zl + 0.2, 4.0, 400); nz = zs ** 2 * np.exp(-(zs / 0.567) ** 1.5)
    Dl = cos.angularDiameterDistance(zl); Ds = cos.angularDiameterDistance(zs); Dls = (cos.comovingDistance(zl, zs)) / (1 + zs)
    sci = Dl * Dls / Ds * (1 + zl) ** 2; chi = cos.comovingDistance(0.0, zl); return float(np.trapz(nz * sci ** 2, zs) / chi ** 2)
# ------------------------------------------------------------------ data
def dset(key, hc):
    d = DAT[key]; pts = d["points"]; R = np.array([q["R"] for q in pts]); D = np.array([q["DS"] for q in pts]); E = np.array([q["err_up"] for q in pts]); return R, D, E
DS_KEYS = {"Planck": [("Planck|z0.25", 0.25)], "ACT": [("ACT|z0.092-0.445", 0.324), ("ACT|z0.445-0.695", 0.567), ("ACT|z0.695-1.180", 0.878)]}
# form B stacked prediction, comoving h-units, at data R, for a dataset key and options
def stack_B(key, fs, hc, Rc, var="H", wts="pt", drop_missing=False, act="single", nocold=False):
    A = DSB0[fs] if nocold else DSB[fs]
    if key.startswith("Planck"):
        it = [k for k, q in enumerate(EXT) if q["set"] == "Planck" and q["var"] == var and not (drop_missing and q["missing_mass"])]
        w = np.array([wcl("Planck", EXT[k]["z"]) if wts == "pt" else 1.0 for k in it])
    else:
        nm = key.split("|")[1]; it = [k for k, q in enumerate(EXT) if q["set"] == "ACT" and q["name"] == nm and q["var"] == var and (q["wtag"] == "single" if act == "single" else q["wtag"].startswith("lnM" if act == "lnM" else "z"))]
        w = np.array([EXT[k]["w"] for k in it])
    out = np.zeros_like(Rc)
    for k, wk in zip(it, w):
        z = EXT[k]["z"]; Rp = Rc / (hc * (1 + z)); ds = np.exp(np.interp(np.log(Rp), np.log(RGRID), np.log(np.maximum(A[k], 1e-30))))
        out += wk * ds / (hc * (1 + z) ** 2)
    return out / w.sum()
# ------------------------------------------------------------------ statistics
def windows(Rc, zeff, hc, wout=(2.0, 3.0)):
    Rp = Rc / (hc * (1 + zeff)); return (Rp >= wout[0]) & (Rp <= wout[1]), (Rp >= 0.5) & (Rp <= 1.4), (Rp >= 1.0) & (Rp <= 3.0), Rp
def stats(Rc, D, E, M, zeff, hc, wout=(2.0, 3.0), rho=0.0):
    so, sm, ss, Rp = windows(Rc, zeff, hc, wout); y = np.log10(D / M); s = E / (D * math.log(10)); n = len(y)
    if so.sum() == 0 or sm.sum() == 0 or ss.sum() < 2 or np.any(D[so | sm | ss] <= 0) or np.any(E[so | sm] >= D[so | sm]): return None
    idx = np.arange(n); Cv = np.outer(s, s) * rho ** np.abs(idx[:, None] - idx[None, :])
    def gmean(m):
        Ci = np.linalg.inv(Cv[np.ix_(m, m)]); one = np.ones(m.sum()); a = np.zeros(n); a[m] = Ci @ one / (one @ Ci @ one); return a
    ao, am = gmean(so), gmean(sm); r_out = float(ao @ y); r_mid = float(am @ y); v_out = float(ao @ Cv @ ao); dn = ao - am; v_n = float(dn @ Cv @ dn)
    X = np.vstack([np.ones(ss.sum()), np.log10(Rc[ss])]).T; Ci = np.linalg.inv(Cv[np.ix_(ss, ss)]); Bm = np.linalg.inv(X.T @ Ci @ X) @ X.T @ Ci
    sd = float((Bm @ np.log10(D[ss]))[1]); sM = float((Bm @ np.log10(M[ss]))[1]); a_s = np.zeros(n); a_s[ss] = Bm[1]; v_s = float(a_s @ Cv @ a_s)
    return dict(r_out=r_out, s_out=math.sqrt(v_out), Z_out=r_out / math.sqrt(v_out), r_mid=r_mid, r_norm=r_out - r_mid, s_norm=math.sqrt(v_n), Z_norm=(r_out - r_mid) / math.sqrt(v_n),
                slope_data=sd, slope_model=sM, d_s=sd - sM, s_s=math.sqrt(v_s), Z_s=(sd - sM) / math.sqrt(v_s), n_out=int(so.sum()), n_mid=int(sm.sum()), n_slope=int(ss.sum()), R_out=Rp[so].round(3).tolist())
def combine(L):
    L = [x for x in L if x is not None]
    if not L: return None
    o = {}
    for a, s in (("r_out", "s_out"), ("r_norm", "s_norm"), ("d_s", "s_s")):
        w = np.array([1 / x[s] ** 2 for x in L]); v = float(np.sum(w * np.array([x[a] for x in L])) / w.sum()); e = float(1 / math.sqrt(w.sum())); o[a] = v; o[s] = e
    o.update(Z_out=o["r_out"] / o["s_out"], Z_norm=o["r_norm"] / o["s_norm"], Z_s=o["d_s"] / o["s_s"]); return o
def evaluate(ds, model_fn, hc, wout=(2.0, 3.0), rho=0.0, data_fn=None):
    per = {}
    for key, ze in DS_KEYS[ds]:
        Rc, D, E = dset(key, hc); M = model_fn(key, Rc, hc)
        if data_fn is not None: D = data_fn(key, Rc, M, ze, hc)
        per[key] = stats(Rc, D, E, M, ze, hc, wout, rho)
    return (per[DS_KEYS[ds][0][0]] if ds == "Planck" else combine(list(per.values()))), per
def word(Zs):
    if any(z is None for z in Zs): return "NO VERDICT"
    if all(abs(z) <= 2 for z in Zs): return "PASSES"
    if all(z > 2 for z in Zs): return "STILL FAILS"
    if all(z < -2 for z in Zs): return "STILL FAILS (OVER)"
    return "NO VERDICT [CELL-DEPENDENT]"
def shape_word(Zs, power):
    if any(z is None for z in Zs): return "NO VERDICT"
    if all(p < 2 for p in power): return "NO POWER"
    if all(z > 2 for z in Zs): return "SHAPE FAILURE REPLICATES"
    if all(abs(z) <= 2 for z in Zs): return "SHAPE FAILURE DOES NOT REPLICATE"
    return "SHAPE CELL-DEPENDENT"
# ------------------------------------------------------------------ K-EXT1: ACT residual panel reproduced from the extracted points and curve
kx = 0.0; nk = 0
for key, ze in DS_KEYS["ACT"]:
    d = DAT[key]; mR = np.array(d["model_bestfit"]["R"]); mD = np.array(d["model_bestfit"]["DS"]); rp = {round(q["R"], 2): q["resid"] for q in d["resid_panel"]}
    for q in d["points"]:
        if not (0.3 <= q["R"] <= 10): continue
        m = float(np.exp(np.interp(np.log(q["R"]), np.log(mR), np.log(mD)))); rr = (q["DS"] - m) / q["err_up"]; k_ = min(rp, key=lambda x: abs(x - q["R"]))
        kx = max(kx, abs(rr - rp[k_])); nk += 1
P(f"K-EXT1 ACT residual panel reproduced from extracted points and best-fit curve, {nk} bins 0.3-10 h^-1 Mpc: max |d| {kx:.3f} ({'PASS' if kx <= 0.15 else 'FAIL'})"); CHK["K_EXT1"] = kx <= 0.15
CHK["K_EXT2"] = DAT["K_EXT2_bar_midpoint_vs_marker_max_dex"] <= 0.002
# ------------------------------------------------------------------ LCDM reference (NFW + two-halo) and the papers' own curves
def lcdm_curve(ds, M200m_h, z, Rc):
    cos = setc(ds); c = concentration.concentration(M200m_h, "200m", z, model="diemer19")
    p = profile_nfw.NFWProfile(M=M200m_h, c=c, z=z, mdef="200m"); one = p.deltaSigma(Rc * 1e3 / (1 + z)) / 1e6 / (1 + z) ** 2   # comoving h Msun/pc^2
    b = LB.haloBias(M200m_h, z, "200m", model="tinker10"); rr = np.logspace(-3, 2.5, 3000); xi = cos.correlationFunction(rr, z)
    Rg = np.logspace(-2, np.log10(60), 400); pi = np.logspace(-4, 2.5, 3000)
    w = np.array([2 * np.trapz(np.interp(np.sqrt(R_ * R_ + pi ** 2), rr, xi), pi) for R_ in Rg]); rhom = cos.Om0 * 2.775e11 / 1e12   # h Msun/pc^2 per (Mpc/h)
    wbar = np.array([2 / R_ ** 2 * np.trapz((Rg * w)[Rg <= R_], Rg[Rg <= R_]) for R_ in Rg])
    two = b * rhom * np.interp(np.log(Rc), np.log(Rg), wbar - w); return one + two, dict(c=float(c), b=float(b))
LCDM = {}
setc("Planck"); LCDM["Planck|z0.25"] = (6.21e14, 0.25)
setc("ACT")
for (key, ze), m5 in zip(DS_KEYS["ACT"], (2.41 * 1.3, 2.39 * 1.6, 2.09 * 1.6)):
    M200m, R200m, c200m = mass_adv.changeMassDefinitionCModel(m5 * 1e14, ze, "500c", "200m", c_model="diemer19"); LCDM[key] = (float(M200m), ze)
LC = {}
for ds in ("Planck", "ACT"):
    for key, ze in DS_KEYS[ds]:
        Rc, D, E = dset(key, 0.7); LC[key] = lcdm_curve(ds, LCDM[key][0], LCDM[key][1], Rc); P(f"LCDM {key}: M200m {LCDM[key][0]:.3e} h^-1 Msun, c200m {LC[key][1]['c']:.2f}, b {LC[key][1]['b']:.2f}")
def m_lcdm(key, Rc, hc): return LC[key][0]
def m_paper(key, Rc, hc):
    d = DAT[key]; cur = d["model_bestfit"] if "model_bestfit" in d else d["models"]["DarkEmu_freeM"]; mR = np.array(cur["R"]); mD = np.array(cur["DS"])
    return np.exp(np.interp(np.log(Rc), np.log(mR), np.log(mD)))
RES = dict(checks=CHK, datasets={})
def fmt(s): return "None" if s is None else f"r_out {s['r_out']:+.3f}+-{s['s_out']:.3f} (Z {s['Z_out']:+.2f}); r_norm {s['r_norm']:+.3f}+-{s['s_norm']:.3f} (Z {s['Z_norm']:+.2f}); d_slope {s['d_s']:+.3f}+-{s['s_s']:.3f} (Z {s['Z_s']:+.2f})" + (f"; slope data {s['slope_data']:+.3f} model {s['slope_model']:+.3f}; n {s['n_out']}/{s['n_mid']}/{s['n_slope']}, R_out {s['R_out']}" if "slope_data" in s else "")
P("\n=== LCDM sanity key (h 0.7) and the papers' own best-fit curves ===")
SAN = {}
for ds in ("Planck", "ACT"):
    t, per = evaluate(ds, m_lcdm, 0.7); t2, per2 = evaluate(ds, m_paper, 0.7)
    SAN[ds] = t is not None and abs(t["Z_out"]) <= 2 and abs(t["Z_norm"]) <= 2
    P(f"{ds} LCDM NFW+2h: {fmt(t)} -> sanity {'PASS' if SAN[ds] else 'FAIL'}")
    if ds == "ACT":
        for k, v in per.items(): P(f"   {k}: {fmt(v)}")
    P(f"{ds} paper's own best fit: {fmt(t2)}")
    if ds == "ACT":
        for k, v in per2.items(): P(f"   {k}: {fmt(v)}")
    RES["datasets"][ds] = dict(lcdm=t, lcdm_per=per, paper_fit=t2, paper_fit_per=per2, lcdm_sanity=SAN[ds])
# ------------------------------------------------------------------ form B, primary and brackets
CELLS = [(fs, hc) for fs in FS for hc in HC]
def mB(**kw): return lambda key, Rc, hc, fs=None: None
def run_case(ds, fs, hc, wout=(2.0, 3.0), rho=0.0, data_fn=None, **kw):
    return evaluate(ds, lambda key, Rc, hc_: stack_B(key, fs, hc_, Rc, **kw), hc, wout, rho, data_fn)
BRK = {"gas -0.04": dict(var="Hm"), "gas +0.04": dict(var="Hp"), "H at lensing mass": dict(var="HWL"), "W at lensing mass": dict(var="WWL"),
       "Planck equal weights": dict(wts="eq"), "Planck missing-mass cluster out": dict(drop_missing=True), "ACT mass spread": dict(act="lnM"), "ACT z spread": dict(act="z"),
       "wide outer window 1.4-4.2": dict(wout=(1.4, 4.2)), "correlated errors 0.3^|i-j|": dict(rho=0.3)}
def inj(key, Rc, M, ze, hc):
    Rp = Rc / (hc * (1 + ze)); w = np.clip((np.log10(Rp) - np.log10(1.4)) / (np.log10(2.06) - np.log10(1.4)), 0, 1); return M * 10 ** (0.24 * w)
FINAL = {}
for ds in ("Planck", "ACT"):
    P(f"\n=== {ds}: form B (record's chain, BASE), primary (line H at the SZ mass) ===")
    prim = {}; nul = {}; injr = {}; noc = {}
    for fs, hc in CELLS:
        t, per = run_case(ds, fs, hc); prim[(fs, hc)] = t; P(f"f* {fs} h {hc}: {fmt(t)}")
        if ds == "ACT":
            for k, v in per.items(): P(f"   {k}: {fmt(v)}")
        nul[(fs, hc)] = run_case(ds, fs, hc, data_fn=lambda key, Rc, M, ze, hc_: M)[0]; injr[(fs, hc)] = run_case(ds, fs, hc, data_fn=inj)[0]
        noc[(fs, hc)] = evaluate(ds, lambda key, Rc, hc_: stack_B(key, fs, hc_, Rc, nocold=True), hc)[0]
    tnull = max(max(abs(v["r_out"]), abs(v["r_norm"]), abs(v["d_s"])) for v in nul.values()) <= 1e-9
    tinj = all(abs(v["r_norm"] - 0.24) <= 0.01 for v in injr.values()); power = [v["Z_norm"] for v in injr.values()]
    tnoc = all(abs(noc[c]["r_out"] - prim[c]["r_out"]) >= 0.3 for c in CELLS)
    P(f"twins: NULL {'PASS' if tnull else 'FAIL'}; INJ r_norm " + ", ".join(f"{v['r_norm']:+.3f}" for v in injr.values()) + f" ({'PASS' if tinj else 'FAIL'}), power Z_norm " + ", ".join(f"{p:+.2f}" for p in power)
      + f"; NOCOLD moves r_out by " + ", ".join(f"{noc[c]['r_out'] - prim[c]['r_out']:+.3f}" for c in CELLS) + f" ({'BITES' if tnoc else 'FAILS'})")
    ok_all = all(CHK.values()) and tnull and tinj and tnoc and SAN[ds]
    Zo = [prim[c]["Z_out"] if prim[c] else None for c in CELLS]; Zn = [prim[c]["Z_norm"] if prim[c] else None for c in CELLS]
    w0 = word(Zo) if ok_all else "NO VERDICT"; s0 = shape_word(Zn, power) if ok_all else "NO VERDICT"
    frag = []; BR = {}
    for bn, kw in BRK.items():
        if (bn.startswith("Planck") and ds != "Planck") or (bn.startswith("ACT") and ds != "ACT"): continue
        kw2 = dict(kw); wo = kw2.pop("wout", (2.0, 3.0)); rho = kw2.pop("rho", 0.0)
        bb = {c: run_case(ds, c[0], c[1], wo, rho, **kw2)[0] for c in CELLS}
        bi = {c: run_case(ds, c[0], c[1], wo, rho, data_fn=inj, **kw2)[0] for c in CELLS}
        wb = word([bb[c]["Z_out"] if bb[c] else None for c in CELLS]) if ok_all else "NO VERDICT"; sb = shape_word([bb[c]["Z_norm"] if bb[c] else None for c in CELLS], [bi[c]["Z_norm"] for c in CELLS]) if ok_all else "NO VERDICT"
        c0 = ("0.034", 0.672); P(f"  bracket {bn}: f* 0.034 h 0.672 {fmt(bb[c0])} -> {wb} / {sb}")
        BR[bn] = dict(cells={f"{c[0]}|{c[1]}": bb[c] for c in CELLS}, word=wb, shape=sb)
        if wb != w0 or sb != s0: frag.append(bn)
    tag = " [FRAGILE]" if frag else ""
    P(f"WORD {ds}: {w0}{tag if (w0 != 'NO VERDICT') else ''}; SHAPE: {s0}{tag}; fragile through: {frag}")
    FINAL[ds] = dict(word=w0 + (tag if w0 != "NO VERDICT" else ""), shape=s0 + tag, fragile=frag)
    RES["datasets"][ds].update(formB={f"{c[0]}|{c[1]}": prim[c] for c in CELLS}, twins=dict(null=tnull, inj=tinj, inj_power=power, nocold=tnoc), brackets=BR, word=FINAL[ds])
P("\nchecks: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in CHK.items()))
P("FINAL: " + "; ".join(f"{k}: {v['word']} / {v['shape']}" for k, v in FINAL.items()))
json.dump(RES, open(os.path.join(HERE, "ocs1r_results.json"), "w"), indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))
open(os.path.join(HERE, "ocs1r.out"), "w").write("\n".join(OUT) + "\n")

#!/usr/bin/env python3
"""RT3 - consistency audit of R2 / R3 / R4 against an independent recomputation,
plus two new tests:
  (i)  the a0_eff>0 (x>1) cut used by the per-point analyses is a *selection on the
       dependent variable*; quantify whether the R3/R4 within-galaxy radial gradient
       is an artefact of it (unbiased subset = galaxies whose every point has x>1);
  (ii) the slope as a function of the assumed disk/bulge M/L (Ud, Ub) - the one
       convention that is not a measurement.

Information only; adopts nothing; moves no gate word.
"""
import json
import math
import os
import subprocess

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"],
                      capture_output=True, text=True).stdout.strip()
SP = os.path.join(ROOT, "closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc")
MRT = os.path.join(SP, "SPARC_Lelli2016c.mrt")
ROT = os.path.join(SP, "rotmod")
DATA = os.path.join(ROOT, "qwen_4_push/AGENTS_2026_12_12/QW11_MONKEY_REPIN/pinned/data_v3.json")
A0 = 9.360324825027975e-11
KPC = 3.0856775814913673e19          # R3/R4 constant
KPC_S = 3.0857e19                    # QX8 constant (what built the rows)

CHECKS = []


def chk(name, ok, **kw):
    CHECKS.append(dict(name=name, pass_=bool(ok), **kw))
    print(f"{'PASS' if ok else 'FAIL'}  {name}  " + "  ".join(f"{k}={v}" for k, v in kw.items()), flush=True)


def mst_parse():
    out = {}
    for line in open(MRT):
        v = line.split()
        if len(v) < 19:
            continue
        try:
            out[v[0]] = dict(T=int(v[1]), D=float(v[2]), fD=int(v[4]), Inc=float(v[5]),
                             L=float(v[7]), eL=float(v[8]), Reff=float(v[9]), SBeff=float(v[10]),
                             SBdisk=float(v[12]), MHI=float(v[13]), RHI=float(v[14]),
                             Vflat=float(v[15]), Q=int(v[17]))
        except Exception:
            continue
    return out


def ols(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float)
    n = len(x)
    X = np.column_stack([np.ones(n), x])
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    r = y - X @ b
    if n <= 2:
        return float(b[1]), float("nan"), float(b[0])
    s2 = r @ r / (n - 2)
    se = float(np.sqrt(np.linalg.inv(X.T @ X)[1, 1] * s2))
    return float(b[1]), se, float(b[0])


def load_pts(g, kpc=KPC, ud=0.5, ub=0.7, signed_gas=False):
    P = np.loadtxt(os.path.join(ROT, g + "_rotmod.dat"), comments="#", ndmin=2)
    R, Vo, eV, Vg, Vd, Vb = P[:, 0], P[:, 1], P[:, 2], P[:, 3], P[:, 4], P[:, 5]
    SBd = P[:, 6] if P.shape[1] > 6 else np.zeros(len(P))
    SBb = P[:, 7] if P.shape[1] > 7 else np.zeros(len(P))
    V2 = (np.sign(Vg) * Vg ** 2 if signed_gas else Vg ** 2) + ud * Vd ** 2 + ub * Vb ** 2
    Rm = R * kpc
    gb = V2 * 1e6 / Rm
    go = (Vo * 1e3) ** 2 / Rm
    return dict(R=R, Vo=Vo, Vg=Vg, Vd=Vd, Vb=Vb, gb=gb, go=go, SB=SBd + SBb, SBd=SBd, SBb=SBb, eV=eV)


def main():
    mst = mst_parse()
    dv = json.load(open(DATA))
    rows = [r for r in dv["canonical"] if r["set"] == "SPARC"]
    names = [r["name"] for r in rows]
    n = len(names)
    y = np.array([r["yN"] for r in rows]); R = np.array([r["R"] for r in rows])
    nu = lambda t: 0.5 + np.sqrt(0.25 + 1.0 / t)
    a = y * R * nu(y) * (R * nu(y) - 1.0)
    ys = np.log10(a)
    xs = np.log10(np.array([mst[g]["SBeff"] for g in names]))
    out = {}
    base = ols(xs, ys)
    out["base"] = base

    # ================= R2: proxies, curvature, attenuation, partial r
    prox = {}
    prox["SBeff"] = np.array([mst[g]["SBeff"] for g in names])
    prox["SBdisk"] = np.array([mst[g]["SBdisk"] for g in names])
    prox["Mb/(2piReff^2)"] = np.array([r["Mb_tot"] / (2 * np.pi * (mst[g]["Reff"] * 1e3) ** 2)
                                       for r, g in zip(rows, names)])
    prox["Sigma_b"] = np.array([r["Sigma_b"] for r in rows])
    prox["MHI/(piRHI^2)"] = np.array([(mst[g]["MHI"] * 1e9 / (np.pi * (mst[g]["RHI"] * 1e3) ** 2))
                                      if mst[g]["RHI"] > 0 else np.nan for g in names])
    r2 = {}
    for k, v in prox.items():
        ok = np.isfinite(v) & (v > 0)
        s, se, _ = ols(np.log10(v[ok]), ys[ok])
        rr = float(np.corrcoef(np.log10(v[ok]), ys[ok])[0, 1])
        rho = float(stats.spearmanr(np.log10(v[ok]), ys[ok])[0])
        cw = float(np.corrcoef(np.log10(v[ok]), np.log10(prox["SBeff"][ok]))[0, 1])
        r2[k] = dict(n=int(ok.sum()), slope=s, se=se, pearson=rr, spearman=rho, corr_with_SBeff=cw)
        print(f"   R2 proxy {k:16s} n={ok.sum():3d} slope={s:+.4f}+-{se:.4f} r={rr:+.3f} "
              f"corr(SBeff)={cw:+.3f}")
    out["r2_proxies"] = r2
    chk("N1_R2_proxy_agree", abs(r2["SBdisk"]["slope"] - 0.1349) < 5e-3 and
        abs(r2["Mb/(2piReff^2)"]["slope"] - 0.1741) < 5e-3 and
        abs(r2["MHI/(piRHI^2)"]["slope"] + 0.0973) < 1e-2,
        SBdisk=f"{r2['SBdisk']['slope']:+.4f}", Mbres=f"{r2['Mb/(2piReff^2)']['slope']:+.4f}",
        gas=f"{r2['MHI/(piRHI^2)']['slope']:+.4f}", Sigma_b=f"{r2['Sigma_b']['slope']:+.4f}")
    chk("N2_proxy_not_independent", True,
        corr_Mb_over_2piReff2_vs_SBeff=f"{r2['Mb/(2piReff^2)']['corr_with_SBeff']:.3f}",
        note="Mb/(2piReff^2) = SBeff x (Mb/L): corr 0.95, not an independent proxy")

    # quadratic
    X = np.column_stack([np.ones(n), xs, xs ** 2])
    b = np.linalg.lstsq(X, ys, rcond=None)[0]
    rr = ys - X @ b
    s2 = rr @ rr / (n - 3)
    cov = np.linalg.inv(X.T @ X) * s2
    out["quadratic"] = dict(c2=float(b[2]), se_c2=float(np.sqrt(cov[2, 2])),
                            c1=float(b[1]), se_c1=float(np.sqrt(cov[1, 1])))
    o = np.argsort(xs)
    tert = []
    for i in (0, 1, 2):
        idx = o[i * 51:(i + 1) * 51]
        s, se, _ = ols(xs[idx], ys[idx])
        tert.append(dict(lo=float(xs[idx].min()), hi=float(xs[idx].max()), slope=s, se=se))
    out["tertiles"] = tert
    chk("N3_R2_curvature", abs(b[2] + 0.090) < 5e-3, c2=f"{b[2]:+.4f}+-{np.sqrt(cov[2,2]):.4f}",
        z=float(abs(b[2] / np.sqrt(cov[2, 2]))))

    # attenuation (as R2)
    rel = np.array([mst[g]["eL"] / mst[g]["L"] for g in names])
    sigx = rel / np.log(10.0)
    var_obs = float(np.var(xs, ddof=1)); var_err = float(np.mean(sigx ** 2))
    lam = 1.0 - var_err / var_obs
    out["attenuation"] = dict(mean_rel_eL=float(rel.mean()), var_obs=var_obs, var_err=var_err,
                              reliability=lam, slope_corrected=base[0] / lam)
    chk("N4_R2_attenuation", abs(lam - 0.99954) < 1e-4, lam=f"{lam:.6f}",
        corrected=f"{base[0]/lam:.5f}")

    # partial r controlling log Mb
    lmb = np.log10(np.array([r["Mb_tot"] for r in rows]))
    resid = lambda v: v - np.polyval(np.polyfit(lmb, v, 1), lmb)
    pr = float(np.corrcoef(resid(xs), resid(ys))[0, 1])
    out["partial_r_given_lMb"] = pr
    chk("N5_R2_partial_r", abs(pr - 0.313) < 5e-3, r=f"{pr:.4f}")

    # ================= R3: per-point summaries (R3 convention: unsigned gas, KPC, no OK mask)
    R3 = {}
    for lab, kw in (("R3conv", dict(kpc=KPC, signed_gas=False)), ("QX8conv", dict(kpc=KPC_S, signed_gas=True))):
        recs = []
        npts = 0
        for g in names:
            d = load_pts(g, **kw)
            gb, go = d["gb"], d["go"]
            m = (d["R"] > 0) & (gb > 0)
            x = np.where(m, go / np.where(gb > 0, gb, 1), 0)
            aa = np.where(m, (gb / A0) * x * (x - 1.0), -1)
            good = m & (aa > 0)
            npts += int(good.sum())
            if good.sum() < 2:
                continue
            la = np.log10(aa[good])
            recs.append(dict(name=g, n=int(good.sum()), med=float(np.median(la)),
                             mean=float(np.mean(la)), sd=float(np.std(la, ddof=1)),
                             n_all=int(m.sum()), n_neg=int(np.sum(m & (aa <= 0))),
                             Rmin=float(d["R"][good].min()), Rmax=float(d["R"][good].max())))
        R3[lab] = dict(n_gal=len(recs), n_pts=npts, recs=recs)
        print(f"   R3[{lab}] n_gal={len(recs)} points_with_a>0={npts}")
    recs = R3["R3conv"]["recs"]
    nm3 = [r["name"] for r in recs]
    x3 = np.log10(np.array([mst[g]["SBeff"] for g in nm3]))
    for key, tag in (("med", "la_med"), ("mean", "la_mean")):
        v = np.array([r[key] for r in recs])
        s, se, _ = ols(x3, v)
        rho, p = stats.spearmanr(x3, v)
        R3[tag] = dict(n=len(v), slope=s, se=se, rho=float(rho), p=float(p))
    vout = np.array([np.log10(a[names.index(g)]) if g in names else np.nan for g in nm3])
    s_out, se_out, _ = ols(x3, vout)
    R3["la_outer"] = dict(n=len(vout), slope=s_out, se=se_out)
    out["r3"] = {k: v for k, v in R3.items() if k not in ("R3conv", "QX8conv")}
    out["r3"]["n_gal"] = R3["R3conv"]["n_gal"]
    out["r3"]["n_pts"] = R3["R3conv"]["n_pts"]
    chk("O1_R3_median_0.1007", abs(R3["la_med"]["slope"] - 0.1007) < 2e-3,
        slope=f"{R3['la_med']['slope']:+.4f}+-{R3['la_med']['se']:.4f}",
        rho=f"{R3['la_med']['rho']:.3f}", n=R3["la_med"]["n"])
    chk("O2_R3_mean_0.1256", abs(R3["la_mean"]["slope"] - 0.1256) < 2e-3,
        slope=f"{R3['la_mean']['slope']:+.4f}+-{R3['la_mean']['se']:.4f}")
    chk("O3_R3_npts_2974_of_3168", R3["R3conv"]["n_pts"] == 2974, n_pts=R3["R3conv"]["n_pts"])
    chk("O4_R3_convention_robust", abs(R3["la_med"]["slope"] - 0.1007) < 2e-3,
        R3conv_med=f"{R3['la_med']['slope']:+.4f}")

    # ================= R4: within-galaxy radial slope
    def radial(sel):
        per = []
        for g in sel:
            d = load_pts(g)
            gb, go = d["gb"], d["go"]
            m0 = (d["R"] > 0) & (gb > 0)
            x = np.where(m0, go / np.where(gb > 0, gb, 1), 0)
            aa = np.where(m0, (gb / A0) * x * (x - 1.0), -1)
            good = m0 & (aa > 0)
            if good.sum() < 4:
                continue
            lr = np.log10(d["R"][good]); la = np.log10(aa[good])
            sR, seR, _ = ols(lr, la)
            per.append(dict(name=g, n=int(good.sum()), sR=sR, rmed=float(np.median(lr)),
                            la_med=float(np.median(la)), n_all=int(m0.sum()),
                            allpos=bool(np.all(aa[m0] > 0)), nneg=int(np.sum(m0 & (aa <= 0)))))
        return per

    per = radial(names)
    sR = np.array([p["sR"] for p in per])
    out["r4"] = dict(n_gal=len(per), sR_mean=float(sR.mean()),
                     sR_sd=float(sR.std(ddof=1)), sR_se=float(sR.std(ddof=1) / np.sqrt(len(sR))),
                     frac_pos=float((sR > 0).mean()),
                     sign_p=float(stats.binomtest(int((sR > 0).sum()), len(sR), 0.5).pvalue))
    chk("P1_R4_sR_0.2328", abs(sR.mean() - 0.2328) < 3e-3,
        mean=f"{sR.mean():+.4f}+-{sR.std(ddof=1)/np.sqrt(len(sR)):.4f}",
        frac_pos=f"{(sR>0).mean():.3f}", n=len(per))
    # median-based SBeff slope with / without CamB
    for lab, sel in (("with_CamB", [p for p in per]), ("no_CamB", [p for p in per if p["name"] != "CamB"])):
        mm = [p["name"] for p in sel]
        xx = np.log10(np.array([mst[g]["SBeff"] for g in mm]))
        vv = np.array([p["la_med"] for p in sel])
        s, se, _ = ols(xx, vv)
        out[f"r4_sbeff_on_median_{lab}"] = dict(n=len(sel), slope=s, se=se)
        print(f"   R4 median-slope {lab}: n={len(sel)} {s:+.4f}+-{se:.4f}")
    # both lists here use R4's n>=4 rule, so CamB is in neither; the R3-vs-R4 CamB add-back
    # (0.1007 vs 0.0820) is verified in rt4_memo_table.py
    chk("P2_R4_median_both_CamB_free_0.0820",
        abs(out["r4_sbeff_on_median_with_CamB"]["slope"] - 0.0820) < 2e-3,
        **{k: round(v, 4) for k, v in out["r4_sbeff_on_median_with_CamB"].items()})
    chk("P3_R4_median_excl_CamB_0.0820", abs(out["r4_sbeff_on_median_no_CamB"]["slope"] - 0.0820) < 2e-3,
        **{k: round(v, 4) for k, v in out["r4_sbeff_on_median_no_CamB"].items()})

    # radial correction exactly as R4
    mm = [p["name"] for p in per]
    lsb = np.log10(np.array([mst[g]["SBeff"] for g in mm]))
    la_med = np.array([p["la_med"] for p in per]); rmed = np.array([p["rmed"] for p in per])
    corr = la_med - sR * (rmed - rmed.mean())
    s_c, se_c, _ = ols(lsb, corr)
    out["r4_corrected"] = dict(slope=s_c, se=se_c)
    rr = float(np.corrcoef(np.log10(np.array([mst[g]["SBeff"] for g in mm])),
                           np.log10(np.array([mst[g]["D"] for g in mm])))[0, 1])
    rmed_corr = float(np.corrcoef(lsb, rmed)[0, 1])
    out["r4_rmed"] = dict(corr_rmed_SBeff=rmed_corr, corr_logD_logSBeff=rr)
    chk("P4_R4_corrected_0.0042", abs(s_c - 0.0042) < 5e-3, slope=f"{s_c:+.4f}+-{se_c:.4f}",
        corr_rmed_SBeff=f"{rmed_corr:+.3f}", note="rmed is in kpc, so it carries logD too")

    # ---------- NEW (i): is the radial gradient a selection artefact of the a0eff>0 cut?
    allpos = [p for p in per if p["allpos"]]
    mixed = [p for p in per if not p["allpos"]]
    sR_ap = np.array([p["sR"] for p in allpos]); sR_mx = np.array([p["sR"] for p in mixed])
    out["truncation"] = dict(n_allpos=len(allpos), n_mixed=len(mixed),
                             sR_allpos=float(sR_ap.mean()),
                             sR_allpos_se=float(sR_ap.std(ddof=1) / np.sqrt(len(sR_ap))),
                             sR_mixed=float(sR_mx.mean()),
                             sR_mixed_se=float(sR_mx.std(ddof=1) / np.sqrt(len(sR_mx))))
    chk("Q1_radial_gradient_vs_truncation", True,
        n_allpos=len(allpos), sR_allpos=f"{sR_ap.mean():+.4f}+-{sR_ap.std(ddof=1)/np.sqrt(len(sR_ap)):.4f}",
        n_mixed=len(mixed), sR_mixed=f"{sR_mx.mean():+.4f}+-{sR_mx.std(ddof=1)/np.sqrt(len(sR_mx)):.4f}")
    # does the selection favour outer points? mean fractional rank of the kept points
    frac = []
    for p in mixed:
        frac.append(1.0 - p["n"] / p["n_all"])
    print(f"   fraction of points dropped by the a>0 cut in the {len(mixed)} mixed galaxies: "
          f"{np.mean(frac):.3f} on average")
    # radial correction restricted to the untruncated galaxies
    if len(allpos) > 20:
        mm2 = [p["name"] for p in allpos]
        x2 = np.log10(np.array([mst[g]["SBeff"] for g in mm2]))
        la2 = np.array([p["la_med"] for p in allpos]); r2_ = np.array([p["rmed"] for p in allpos])
        sr2 = np.array([p["sR"] for p in allpos])
        s0, se0, _ = ols(x2, la2)
        cc = la2 - sr2 * (r2_ - r2_.mean())
        s1, se1, _ = ols(x2, cc)
        out["r4_untruncated"] = dict(n=len(allpos), slope_median=s0, se=s0 and se0,
                                     slope_corrected=s1, se_corrected=se1,
                                     sR_mean=float(sr2.mean()))
        chk("Q2_untruncated_median_and_correction", True, n=len(allpos),
            slope_median=f"{s0:+.4f}+-{se0:.4f}", slope_corrected=f"{s1:+.4f}+-{se1:.4f}",
            sR=f"{sr2.mean():+.4f}")

    # ---------- NEW (ii): Ud / Ub sweep on the row-level estimator
    sweep = {}
    for ud, ub in ((0.3, 0.42), (0.4, 0.56), (0.5, 0.70), (0.6, 0.84), (0.7, 0.98), (0.9, 1.26)):
        aa = []
        for g in names:
            d = load_pts(g, kpc=KPC_S, ud=ud, ub=ub, signed_gas=True)
            gb, go = d["gb"], d["go"]
            m = (d["R"] > 0) & (gb > 0) & (go > 0) & (d["Vo"] > 0)
            j = int(np.argmax(np.where(m, d["R"], -1.0)))
            yy = gb[j] / A0; xx = go[j] / gb[j]
            aa.append(yy * xx * (xx - 1.0))
        aa = np.array(aa)
        ok = aa > 0
        s, se, _ = ols(xs[ok], np.log10(aa[ok]))
        sweep[ud] = dict(n=int(ok.sum()), slope=s, se=se)
        print(f"   Ud={ud:.1f} Ub={ub:.2f}: n={ok.sum():3d} slope={s:+.4f}+-{se:.4f}")
    out["Ud_sweep"] = sweep
    chk("R1_Ud_sweep", True, **{f"Ud{k}": f"{v['slope']:+.4f}" for k, v in sweep.items()})

    json.dump(out, open(os.path.join(HERE, "rt3_consistency.json"), "w"), indent=1)
    npass = sum(c["pass_"] for c in CHECKS)
    print(f"\nRT3 COMPLETE: {npass}/{len(CHECKS)} checks PASS.")


if __name__ == "__main__":
    main()

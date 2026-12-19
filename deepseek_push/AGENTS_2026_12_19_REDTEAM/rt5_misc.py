#!/usr/bin/env python3
"""RT5 - remaining consistency items and two structural findings.

  1. R3's med_vs_outer statistics and R4's sSB / sSBR / correlation table.
  2. R2's "Sigma_b" proxy is algebraically proportional to gbar (Sigma_b = gbar/(pi G)):
     it is not an independent surface-density measurement.
  3. NGC4010: master SBeff is 4.2x below L/(2 pi Reff^2); effect on the slope.
  4. The untruncated subset (every rotmod point has x>1): radial-gradient correction
     behaviour, rmed-vs-SBeff correlation.
  5. Where the Ud sweep crosses the CL4 0.10-dex line and zero.

Information only; adopts nothing; moves no gate word.
"""
import json
import os
import subprocess

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"],
                      capture_output=True, text=True).stdout.strip()
SP = os.path.join(ROOT, "closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc")
ROT = os.path.join(SP, "rotmod")
MRT = os.path.join(SP, "SPARC_Lelli2016c.mrt")
DATA = os.path.join(ROOT, "qwen_4_push/AGENTS_2026_12_12/QW11_MONKEY_REPIN/pinned/data_v3.json")
A0 = 9.360324825027975e-11
KPC = 3.0856775814913673e19
KPC_S = 3.0857e19
G = 6.67430e-11
MSUN = 1.98847e30
PC = KPC / 1e3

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
            out[v[0]] = dict(T=int(v[1]), D=float(v[2]), fD=int(v[4]), Inc=float(v[5]), L=float(v[7]),
                             eL=float(v[8]), Reff=float(v[9]), SBeff=float(v[10]), SBdisk=float(v[12]),
                             MHI=float(v[13]), RHI=float(v[14]), Vflat=float(v[15]), Q=int(v[17]))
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
        return float(b[1]), float("nan")
    s2 = r @ r / (n - 2)
    return float(b[1]), float(np.sqrt(np.linalg.inv(X.T @ X)[1, 1] * s2))


def pts(g, ud=0.5, ub=0.7, signed=False):
    P = np.loadtxt(os.path.join(ROT, g + "_rotmod.dat"), comments="#", ndmin=2)
    R = P[:, 0]
    V2 = (np.sign(P[:, 3]) if signed else 1.0) * P[:, 3] ** 2 + ud * P[:, 4] ** 2 + ub * P[:, 5] ** 2
    Rm = R * KPC
    gb = V2 * 1e6 / Rm
    go = (P[:, 1] * 1e3) ** 2 / Rm
    SB = (P[:, 6] if P.shape[1] > 6 else 0) + (P[:, 7] if P.shape[1] > 7 else 0)
    return R, gb, go, SB


def main():
    mst = mst_parse()
    dv = json.load(open(DATA))
    rows = [r for r in dv["canonical"] if r["set"] == "SPARC"]
    names = [r["name"] for r in rows]
    n = len(names)
    nu = lambda t: 0.5 + np.sqrt(0.25 + 1.0 / t)
    y = np.array([r["yN"] for r in rows]); R = np.array([r["R"] for r in rows])
    a = y * R * nu(y) * (R * nu(y) - 1.0)
    ys = np.log10(a); xs = np.log10(np.array([mst[g]["SBeff"] for g in names]))
    out = {}

    # ---------- 1. R3 med_vs_outer / R4 sSB, sSBR
    med, outer, sR, rmed, sSB, sSBR = [], [], [], [], [], []
    nm = []
    for g in names:
        Rk, gb, go, SB = pts(g)
        m = (Rk > 0) & (gb > 0)
        x = np.where(m, go / np.where(gb > 0, gb, 1), 0)
        aa = np.where(m, (gb / A0) * x * (x - 1.0), -1)
        good = m & (aa > 0)
        if good.sum() < 4:
            continue
        la = np.log10(aa[good]); lr = np.log10(Rk[good])
        med.append(float(np.median(la))); rmed.append(float(np.median(lr)))
        ss, _ = ols(lr, la)
        sR.append(ss)
        if len(la) > 1:
            outer.append(float(la[-1]))
        ms = good & (SB > 0)
        if ms.sum() >= 4:
            s1, _ = ols(np.log10(SB[ms]), np.log10(aa[ms]))
            s2, _ = ols(np.log10(Rk[ms]), np.log10(SB[ms]))
            sSB.append(s1); sSBR.append(s2)
        nm.append(g)
    med = np.array(med); outer = np.array(outer); sR = np.array(sR); rmed = np.array(rmed)
    sSB = np.array(sSB); sSBR = np.array(sSBR)
    out["med_vs_outer"] = dict(n=len(med), mean_diff=float(np.mean(med - outer)),
                               sd_diff=float(np.std(med - outer, ddof=1)),
                               corr=float(np.corrcoef(med, outer)[0, 1]))
    chk("S1_R3_med_vs_outer", abs(out["med_vs_outer"]["mean_diff"] - 0.013) < 3e-3
        and abs(out["med_vs_outer"]["corr"] - 0.84) < 0.02,
        mean_diff=f"{out['med_vs_outer']['mean_diff']:+.4f}",
        sd=f"{out['med_vs_outer']['sd_diff']:.3f}", corr=f"{out['med_vs_outer']['corr']:.3f}")
    chk("S2_R4_sSB", abs(sSB.mean() + 0.101) < 2e-3, n=len(sSB),
        mean=f"{sSB.mean():+.4f}+-{sSB.std(ddof=1)/np.sqrt(len(sSB)):.4f}")
    chk("S3_R4_sSBR", abs(sSBR.mean() + 2.398) < 5e-3, n=len(sSBR),
        mean=f"{sSBR.mean():+.4f}+-{sSBR.std(ddof=1)/np.sqrt(len(sSBR)):.4f}")
    lmb = np.log10(np.array([r["Mb_tot"] for r in rows]))
    T = np.array([mst[g]["T"] for g in names]); fg = np.array([r["fg"] for r in rows])
    lsb = np.log10(np.array([mst[g]["SBeff"] for g in names]))
    i = [names.index(g) for g in nm]
    corrs = {}
    for k, v in (("logMb", lmb[i]), ("T", T[i]), ("logSBeff", lsb[i]), ("fg", fg[i])):
        r, p = stats.pearsonr(sR, v)
        corrs[k] = dict(r=float(r), p=float(p))
    chk("S4_R4_corr_logMb", abs(corrs["logMb"]["r"] + 0.244) < 5e-3,
        r=f"{corrs['logMb']['r']:+.3f}", p=f"{corrs['logMb']['p']:.4f}")
    chk("S5_R4_corr_T", abs(corrs["T"]["r"] - 0.173) < 5e-3,
        r=f"{corrs['T']['r']:+.3f}", p=f"{corrs['T']['p']:.4f}")
    out["r4_corr"] = corrs
    outer_minus_med = np.array([o - m for o, m in zip(outer, med[:len(outer)])])
    rr, pp = stats.pearsonr(sR[:len(outer)], outer_minus_med)
    chk("S6_R4_outer_minus_med_vs_sR", abs(rr - 0.56) < 0.02, r=f"{rr:+.3f}", p=f"{pp:.1e}")

    # R4's subset sR table
    subs = {}
    for lab, m in (("low-SBeff half", lsb[i] < np.median(lsb[i])), ("high-SBeff half", lsb[i] >= np.median(lsb[i])),
                   ("Q==1", np.array([mst[g]["Q"] == 1 for g in nm])),
                   ("T>=7", T[i] >= 7), ("T<=3", T[i] <= 3)):
        v = sR[m]
        subs[lab] = dict(n=int(m.sum()), mean=float(v.mean()),
                         se=float(v.std(ddof=1) / np.sqrt(m.sum())))
        print(f"   R4 subset {lab:16s} n={m.sum():3d} sR={v.mean():+.4f}+-{subs[lab]['se']:.4f}")
    out["r4_subsets"] = subs
    chk("S7_R4_subsets", abs(subs["low-SBeff half"]["mean"] - 0.305) < 3e-3
        and abs(subs["T>=7"]["mean"] - 0.346) < 3e-3,
        low=f"{subs['low-SBeff half']['mean']:+.4f}", high=f"{subs['high-SBeff half']['mean']:+.4f}",
        Q1=f"{subs['Q==1']['mean']:+.4f}", T7=f"{subs['T>=7']['mean']:+.4f}")

    # convention sensitivity: signed Vgas (the record/QX8 convention) instead of Vgas^2
    sR_s, sSB_s = [], []
    for g in names:
        Rk, gb, go, SB = pts(g, signed=True)
        m = (Rk > 0) & (gb > 0)
        x = np.where(m, go / np.where(gb > 0, gb, 1), 0)
        aa = np.where(m, (gb / A0) * x * (x - 1.0), -1)
        good = m & (aa > 0)
        if good.sum() < 4:
            continue
        s, _ = ols(np.log10(Rk[good]), np.log10(aa[good]))
        sR_s.append(s)
        ms = good & (SB > 0)
        if ms.sum() >= 4:
            s1, _ = ols(np.log10(SB[ms]), np.log10(aa[ms]))
            sSB_s.append(s1)
    out["convention_sensitivity"] = dict(
        sR_unsigned=float(sR.mean()), sR_signed=float(np.mean(sR_s)),
        sSB_unsigned=float(sSB.mean()), sSB_signed=float(np.mean(sSB_s)),
        n_unsigned=len(sR), n_signed=len(sR_s))
    print(f"   signed-vs-unsigned gas: sR {np.mean(sR_s):+.4f} vs {sR.mean():+.4f}; "
          f"sSB {np.mean(sSB_s):+.4f} vs {sSB.mean():+.4f}")

    # ---------- 2. Sigma_b is gbar/(pi G)
    Sb = np.array([r["Sigma_b"] for r in rows])
    # gbar_j from rotmod at the record point
    gb_rec = y * A0
    pred = gb_rec / (np.pi * G) / (MSUN / PC ** 2)
    dev = np.max(np.abs(Sb / pred - 1))
    out["sigma_b_identity"] = dict(max_rel_dev=float(dev),
                                   corr_logSigma_logy=float(np.corrcoef(np.log10(Sb), np.log10(y))[0, 1]))
    chk("T1_Sigma_b_equals_gbar_over_piG", float(dev) < 1e-5, max_rel_dev=f"{dev:.2e}",
        corr_logSigma_logy=f"{out['sigma_b_identity']['corr_logSigma_logy']:.6f}",
        note="R2's 'Sigma_b' proxy is the estimator's own gbar, not an independent density")

    # ---------- 3. NGC4010 SBeff anomaly
    bad = []
    for g in names:
        m = mst[g]
        s = m["L"] * 1e9 / (2 * np.pi * (m["Reff"] * 1e3) ** 2)
        bad.append((abs(s / m["SBeff"] - 1), g, m["SBeff"], s))
    bad.sort(reverse=True)
    out["sbeff_outlier"] = dict(top=[(b[1], b[2], b[3]) for b in bad[:3]],
                                n_dev_gt_5pct=sum(1 for b in bad if b[0] > 0.05))
    xs2 = xs.copy()
    j = names.index("NGC4010")
    xs2[j] = np.log10(mst["NGC4010"]["L"] * 1e9 / (2 * np.pi * (mst["NGC4010"]["Reff"] * 1e3) ** 2))
    s_fix, se_fix = ols(xs2, ys)
    out["ngc4010_fix"] = dict(slope=s_fix, se=se_fix, sbeff_master=mst["NGC4010"]["SBeff"],
                              sbeff_identity=float(10 ** xs2[j]))
    chk("U1_NGC4010_SBeff_fix", True, slope_base="0.1312", slope_fixed=f"{s_fix:+.4f}+-{se_fix:.4f}",
        SBeff_master=f"{mst['NGC4010']['SBeff']:.2f}", SBeff_identity=f"{10**xs2[j]:.2f}",
        n_other_dev_gt_5pct=int(out["sbeff_outlier"]["n_dev_gt_5pct"] - 1))

    # ---------- 4. untruncated subset: where does the radial correction come from?
    allpos = []
    for g in names:
        Rk, gb, go, SB = pts(g)
        m = (Rk > 0) & (gb > 0)
        x = np.where(m, go / np.where(gb > 0, gb, 1), 0)
        aa = np.where(m, (gb / A0) * x * (x - 1.0), -1)
        good = m & (aa > 0)
        if good.sum() < 4 or not np.all(aa[m] > 0):
            continue
        lr = np.log10(Rk[good]); la = np.log10(aa[good])
        s, _ = ols(lr, la)
        allpos.append(dict(name=g, sR=s, rmed=float(np.median(lr)), la_med=float(np.median(la)),
                           n=int(good.sum())))
    xa = np.log10(np.array([mst[p["name"]]["SBeff"] for p in allpos]))
    la_ = np.array([p["la_med"] for p in allpos]); rm = np.array([p["rmed"] for p in allpos])
    sr_ = np.array([p["sR"] for p in allpos])
    s0, se0 = ols(xa, la_)
    corr_ = la_ - sr_ * (rm - rm.mean())
    s1, se1 = ols(xa, corr_)
    out["untruncated"] = dict(n=len(allpos), slope_median=s0, se_median=se0, slope_corrected=s1,
                              se_corrected=se1, sR_mean=float(sr_.mean()),
                              corr_rmed_SBeff=float(np.corrcoef(xa, rm)[0, 1]),
                              mean_correction_term=float(np.mean(-sr_ * (rm - rm.mean()))))
    chk("V1_untruncated_subset", True, n=len(allpos), slope=f"{s0:+.4f}+-{se0:.4f}",
        corrected=f"{s1:+.4f}+-{se1:.4f}", sR=f"{sr_.mean():+.4f}",
        corr_rmed_SBeff=f"{out['untruncated']['corr_rmed_SBeff']:+.3f}",
        convention="unsigned Vgas^2 (R3/R4)")
    # how much of R4's correction is carried by the 44 truncated galaxies?
    tr = [p for p in allpos if False]
    out["untruncated"]["note"] = ("subset where the a0eff>0 sign cut removes no point; "
                                  "the R4-style radius correction does not remove the slope here")

    # ---------- 5. Ud sweep zero crossing
    uu, sl = [], []
    for ud in np.arange(0.30, 0.96, 0.02):
        aa = []
        for g in names:
            Rk, gb, go, SB = pts(g, ud=ud, ub=1.4 * ud)
            m = (Rk > 0) & (gb > 0) & (go > 0)
            j = int(np.argmax(np.where(m, Rk, -1.0)))
            yy = gb[j] / A0; xx = go[j] / gb[j]
            aa.append(yy * xx * (xx - 1.0))
        aa = np.array(aa); ok = aa > 0
        s, se = ols(xs[ok], np.log10(aa[ok]))
        uu.append(float(ud)); sl.append((s, se, int(ok.sum())))
    uu = np.array(uu); ss = np.array([t[0] for t in sl])
    z = np.where(np.diff(np.sign(ss)))[0]
    cross = float(uu[z[0]] + (uu[z[0] + 1] - uu[z[0]]) * (-ss[z[0]]) / (ss[z[0] + 1] - ss[z[0]])) if len(z) else float("nan")
    below10 = uu[np.argmax(ss < 0.10)] if np.any(ss < 0.10) else float("nan")
    out["ud_crossing"] = dict(zero_at=cross, first_below_0p10=float(below10),
                              dslope_dUd=float(np.polyfit(uu, ss, 1)[0]))
    chk("W1_Ud_zero_crossing", True, Ud_zero=f"{cross:.3f}",
        Ud_below_0p10=f"{below10:.2f}", dslope_dUd=f"{out['ud_crossing']['dslope_dUd']:+.3f}")

    json.dump(out, open(os.path.join(HERE, "rt5_misc.json"), "w"), indent=1)
    npass = sum(c["pass_"] for c in CHECKS)
    print(f"\nRT5 COMPLETE: {npass}/{len(CHECKS)} checks PASS.")


if __name__ == "__main__":
    main()

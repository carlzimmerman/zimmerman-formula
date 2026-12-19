#!/usr/bin/env python3
"""R4 — anatomy of the within-galaxy radial gradient of a0_eff (R3) and whether it affects
the SBeff slope.

- per-galaxy slope of log10 a0_eff vs log10 R (all a0eff>0 points) and vs log10 SB (SB>0)
- sign test / distribution / correlations with galaxy properties
- radial-trend-corrected a0_eff regression on SBeff (common radius reference)
Information only; no gate word; footings never pooled.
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
MRT = os.path.join(SP, "SPARC_Lelli2016c.mrt")
DATA = os.path.join(ROOT, "qwen_4_push/AGENTS_2026_12_12/QW11_MONKEY_REPIN/pinned/data_v3.json")
A0 = 9.360324825027975e-11
KPC = 3.0856775814913673e19
UD, UB = 0.5, 0.7


def parse_master():
    out = {}
    for l in open(MRT):
        f = l.split()
        if len(f) < 19:
            continue
        try:
            out[f[0]] = dict(T=float(f[1]), Inc=float(f[5]), L=float(f[7]), Reff=float(f[9]),
                             SBeff=float(f[10]), Q=int(f[17]), Vflat=float(f[15]))
        except Exception:
            continue
    return out


def load(g):
    fn = os.path.join(SP, "rotmod", f"{g}_rotmod.dat")
    if not os.path.exists(fn):
        return None
    P = []
    for line in open(fn):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        if len(f) >= 8:
            P.append([float(x) for x in f[:8]])
    return np.array(P) if P else None


def ols(x, y):
    n = len(x)
    X = np.column_stack([np.ones(n), x])
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    r = y - X @ b
    if n <= 2:
        return float(b[1]), np.nan
    s2 = r @ r / (n - 2)
    se = np.sqrt(np.linalg.inv(X.T @ X)[1, 1] * s2)
    return float(b[1]), float(se)


def main():
    mst = parse_master()
    dv = json.load(open(DATA))
    rec = {r["name"]: r for r in dv["canonical"] if r["set"] == "SPARC" if True}
    names = sorted(rec)
    out = {}
    per = []
    for g in names:
        P = load(g)
        if P is None:
            continue
        R, Vo, eV, Vg, Vd, Vb, SBd, SBb = P.T
        V2 = Vg ** 2 + UD * Vd ** 2 + UB * Vb ** 2
        gbar = V2 * 1e6 / (R * KPC)
        gobs = Vo ** 2 * 1e6 / (R * KPC)
        a = (gbar / A0) * (gobs / gbar) * (gobs / gbar - 1.0)
        m = (a > 0) & (gbar > 0) & (R > 0)
        if m.sum() < 4:
            continue
        lr = np.log10(R[m]); la = np.log10(a[m])
        sR, seR = ols(lr, la)
        SB = SBd + SBb
        ms = m & (SB > 0)
        sSB = np.nan; sSBR = np.nan
        if ms.sum() >= 4:
            sSB, _ = ols(np.log10(SB[ms]), np.log10(a[ms]))
            sSBR, _ = ols(np.log10(R[ms]), np.log10(SB[ms]))
        per.append(dict(name=g, n=int(m.sum()), sR=sR, seR=seR, sSB=sSB, sSBR=sSBR,
                        SBeff=mst[g]["SBeff"], T=mst[g]["T"], Vflat=mst[g]["Vflat"],
                        fg=rec[g]["fg"], Mb=rec[g]["Mb_tot"],
                        la_med=float(np.median(la)), la_outer=float(la[-1]) if len(la) else np.nan,
                        rmed=float(np.median(lr))))
    out["n_gal"] = len(per)
    sR = np.array([p["sR"] for p in per])
    out["sR"] = dict(mean=float(sR.mean()), sd=float(sR.std(ddof=1)),
                     se=float(sR.std(ddof=1) / np.sqrt(len(sR))), median=float(np.median(sR)),
                     frac_pos=float((sR > 0).mean()),
                     sign_p=float(stats.binomtest(int((sR > 0).sum()), len(sR), 0.5).pvalue))
    sSB = np.array([p["sSB"] for p in per]); ok = np.isfinite(sSB)
    out["sSB"] = dict(n=int(ok.sum()), mean=float(sSB[ok].mean()),
                      se=float(sSB[ok].std(ddof=1) / np.sqrt(ok.sum())))
    sSBR = np.array([p["sSBR"] for p in per]); ok2 = np.isfinite(sSBR)
    out["sSBR"] = dict(n=int(ok2.sum()), mean=float(sSBR[ok2].mean()),
                       se=float(sSBR[ok2].std(ddof=1) / np.sqrt(ok2.sum())))

    # correlations of the radial slope with properties
    props = {}
    lsb = np.log10(np.array([p["SBeff"] for p in per]))
    lmb = np.log10(np.array([p["Mb"] for p in per]))
    fg = np.array([p["fg"] for p in per])
    T = np.array([p["T"] for p in per])
    for k, v in (("log SBeff", lsb), ("log Mb", lmb), ("fg", fg), ("T", T)):
        r, p = stats.pearsonr(sR, v)
        rho, pr = stats.spearmanr(sR, v)
        props[k] = dict(r=float(r), p=float(p), rho=float(rho), prho=float(pr))
    out["corr_radial_slope"] = props

    # SBeff slope on a0eff corrected to the median radius
    la_med = np.array([p["la_med"] for p in per]); rmed = np.array([p["rmed"] for p in per])
    s_sb, se_sb = ols(lsb, la_med)
    out["sbeff_on_median"] = dict(slope=s_sb, se=se_sb)
    # per-galaxy radial-gradient correction: la_corr = la_med - sR*(rmed - mean rmed)
    la_corr = la_med - sR * (rmed - rmed.mean())
    s_c, se_c = ols(lsb, la_corr)
    out["sbeff_radial_corrected"] = dict(slope=s_c, se=se_c)
    # outer-point value (record estimator): correlate radial slope with (la_outer-la_med)
    diff = np.array([p["la_outer"] - p["la_med"] for p in per])
    r, p = stats.pearsonr(sR, diff)
    out["outer_minus_med_vs_sR"] = dict(r=float(r), p=float(p), mean=float(diff.mean()))

    # split by SBeff halves: radial slope
    for lab, mm in (("low-SBeff half", lsb < np.median(lsb)), ("high-SBeff half", lsb >= np.median(lsb))):
        v = sR[mm]
        out[lab] = dict(n=int(mm.sum()), mean_sR=float(v.mean()),
                        se=float(v.std(ddof=1) / np.sqrt(len(v))))
    # radial slope by quality / T
    for lab, mm in (("Q==1", np.array([mst[p["name"]]["Q"] == 1 for p in per])),
                    ("T>=7", T >= 7), ("T<=3", T <= 3)):
        v = sR[mm]
        if len(v):
            out[lab] = dict(n=int(mm.sum()), mean_sR=float(v.mean()),
                            se=float(v.std(ddof=1) / np.sqrt(len(v))))
    # excluded: does splitting on radial slope (0) change the SBeff slope?
    med = la_med - sR * (rmed - rmed.mean())
    for lab, mm in (("sR<0", sR < 0), ("sR>=0", sR >= 0)):
        okm = mm & np.isfinite(med)
        s0, se0 = ols(lsb[okm], la_med[okm])
        out["sbeff_by_sign_" + lab] = dict(n=int(okm.sum()), slope=s0, se=se0)

    json.dump(out, open(os.path.join(HERE, "r4_radial.json"), "w"), indent=1)
    for k in ("sR", "sSB", "sSBR", "corr_radial_slope", "sbeff_on_median",
              "sbeff_radial_corrected", "outer_minus_med_vs_sR"):
        print(k, out[k])
    for k in out:
        if k.startswith("low-") or k.startswith("high-") or k in ("Q==1", "T>=7", "T<=3") or \
           k.startswith("sbeff_by_sign"):
            print(" ", k, out[k])


if __name__ == "__main__":
    main()

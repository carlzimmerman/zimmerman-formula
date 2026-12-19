#!/usr/bin/env python3
"""R7 step 1 — reproduce the D1b weighting zoo on the real data, plus the
cut-ablation table that says which cut carries the unweighted mean.

Target (from R6 / ledger):
  n_gal 151, n_pts 2700, unweighted -0.1011 +- 0.0299, median -0.061,
  pooled FE -0.0082, n-weighted -0.0525, IVW +0.0383,
  RE -0.0527 +- 0.0141, Q(150) 3424, SD 0.368, median se 0.067, 58.3% negative.

Writes r7_zoo.json.  Information only; no gate word.
"""
import json
import os

import numpy as np
from scipy import stats

from r7_common import (A0, HERE, NMIN, SBSIG_MIN, collect, gal_slope,
                       gbar_gobs, load_master, load_rows, rotmod, zoo)

TARGETS = dict(n_gal=151, n_pts=2700, unweighted_mean=-0.1011,
               unweighted_se=0.0299, median=-0.061, pooled_fe=-0.0082,
               n_weighted=-0.0525, ivw_mean=0.0383,
               random_effects_mean=-0.0527, random_effects_se=0.0141,
               Q=3424.0, sd_slopes=0.368, median_se_per_gal=0.067,
               neg_frac=0.583)


def per_gal_table(sb_floor=False, drop_pos=False, nmin=NMIN, sbsig=SBSIG_MIN):
    rows = load_rows()
    S, N, VAR, SE, PG = [], [], [], [], []
    for r in rows:
        P = rotmod(r["name"])
        gbar, gobs = gbar_gobs(P)
        a = (gbar / A0) * (gobs / gbar) * (gobs / gbar - 1.0)
        SB = P[:, 6] + P[:, 7]
        res = gal_slope(SB, a, nmin=nmin, sbsig_min=sbsig,
                        drop_pos=drop_pos, sb_floor=sb_floor)
        if res is None:
            continue
        S.append(res["slope"]); N.append(res["n"]); VAR.append(res["var"])
        SE.append(res["se"])
        PG.append(dict(name=r["name"], slope=res["slope"], se=res["se"], n=res["n"],
                       var=res["var"],
                       gbar_med=float(np.median(gbar)),
                       gbar_u=float(np.median(gbar / A0)),
                       logMb=float(np.log10(r["Mb_tot"])) if r.get("Mb_tot") else np.nan))
    return (np.array(S), np.array(N), np.array(VAR), np.array(SE), PG)


def main():
    out = {}
    S, N, VAR, SE, PG = per_gal_table()
    z = zoo(S, N, VAR, SE)
    z["sign_p"] = float(stats.binomtest(int((S < 0).sum()), len(S)).pvalue)
    out["baseline"] = z
    out["targets"] = TARGETS
    out["reproduction"] = {}
    for k, t in TARGETS.items():
        g = z.get(k, float("nan"))
        if k in ("n_gal", "n_pts"):
            out["reproduction"][k] = dict(target=t, got=int(g), ok=bool(g == t))
            continue
        tol = max(5e-3 * abs(t), 6e-4)
        out["reproduction"][k] = dict(target=t, got=float(g),
                                      rel=float(abs(g - t) / max(abs(t), 1e-12)),
                                      ok=bool(abs(g - t) <= tol))
    out["all_reproduced"] = all(v["ok"] for v in out["reproduction"].values())

    # ---- cut ablation on the real data -------------------------------------
    ab = {}
    for lab, kw in (("baseline", {}),
                    ("nmin3", dict(nmin=3)),
                    ("nmin5", dict(nmin=5)),
                    ("nmin6", dict(nmin=6)),
                    ("sbsig0", dict(sbsig=0.0)),
                    ("sbsig0.10", dict(sbsig=0.10)),
                    ("sb_floor(retain SB==0 pts)", dict(sb_floor=True)),
                    ("no a0eff>0 cut (log|a0eff|)", dict(drop_pos=True))):
        s2, n2, v2, e2, _ = per_gal_table(**kw)
        q = zoo(s2, n2, v2, e2) if len(s2) > 2 else {}
        ab[lab] = dict(n_gal=int(len(s2)), n_pts=int(n2.sum()),
                       unweighted_mean=float(s2.mean()) if len(s2) else np.nan,
                       unweighted_se=float(s2.std(ddof=1) / np.sqrt(len(s2))) if len(s2) > 1 else np.nan,
                       pooled_fe=q.get("pooled_fe"), median=float(np.median(s2)) if len(s2) else np.nan,
                       neg_frac=float((s2 < 0).mean()) if len(s2) else np.nan)
    out["cut_ablation_real"] = ab

    # how many points does each cut remove, galaxy by galaxy
    rows = load_rows()
    cnt = dict(pts=0, n_a0pos=0, n_sbpos=0, n_both=0, n_gbarpos=0, cut_a0=0, cut_sb=0)
    for r in rows:
        P = rotmod(r["name"])
        gbar, gobs = gbar_gobs(P)
        a = (gbar / A0) * (gobs / gbar) * (gobs / gbar - 1.0)
        SB = P[:, 6] + P[:, 7]
        cnt["pts"] += len(P)
        cnt["n_gbarpos"] += int((gbar > 0).sum())
        cnt["n_a0pos"] += int((a > 0).sum())
        cnt["n_sbpos"] += int((SB > 0).sum())
        cnt["n_both"] += int(((a > 0) & (SB > 0)).sum())
        cnt["cut_a0"] += int(((a <= 0) & (SB > 0)).sum())
        cnt["cut_sb"] += int(((SB <= 0) & (a > 0)).sum())
    out["point_cuts"] = cnt

    # ---- where does the slope live: dependence on median acceleration -----
    S = np.array([p["slope"] for p in PG]); gu = np.array([p["gbar_u"] for p in PG])
    n = np.array([p["n"] for p in PG]); se = np.array([p["se"] for p in PG])
    lm = np.array([p["logMb"] for p in PG])
    ok = np.isfinite(lm)
    out["structure"] = {}
    for lo, hi, lab in ((0, 0.3, "gbar/a0 < 0.3"), (0.3, 1.0, "0.3-1"),
                        (1.0, 3.0, "1-3"), (3.0, 1e9, ">3")):
        m = (gu >= lo) & (gu < hi)
        out["structure"][lab] = dict(n=int(m.sum()), mean=float(S[m].mean()) if m.sum() else np.nan,
                                     se=float(S[m].std(ddof=1) / np.sqrt(m.sum())) if m.sum() > 1 else np.nan)
    out["structure"]["corr_slope_loggbaru"] = float(np.corrcoef(np.log10(gu), S)[0, 1])
    out["structure"]["corr_slope_logMb"] = float(np.corrcoef(lm[ok], S[ok])[0, 1])
    out["structure"]["slope_vs_logMb_ols"] = [float(x) for x in
                                              np.polyfit(lm[ok], S[ok], 1)[::-1]]
    # mean within-galaxy dlog gbar / dlog SB  (the gain that multiplies the
    # estimator's intrinsic dlog(a0_eff/a0)/dlog gbar)
    gains = []
    for r in rows:
        P = rotmod(r["name"])
        gbar, gobs = gbar_gobs(P)
        a = (gbar / A0) * (gobs / gbar) * (gobs / gbar - 1.0)
        SB = P[:, 6] + P[:, 7]
        m = (a > 0) & (SB > 0)
        if m.sum() < NMIN or np.log10(SB[m]).std(ddof=1) < SBSIG_MIN:
            continue
        x = np.log10(SB[m]); y = np.log10(gbar[m])
        if x.std() == 0:
            continue
        gains.append(np.polyfit(x, y, 1)[0])
    gains = np.array(gains)
    out["structure"]["gain_dloggbar_dlogSB"] = dict(
        mean=float(gains.mean()), median=float(np.median(gains)),
        sd=float(gains.std(ddof=1)), n=int(len(gains)),
        corr_with_slope=float(np.corrcoef(gains, S[:len(gains)])[0, 1]) if len(gains) == len(S) else None)

    # the analytic estimator-geometry prediction, no noise, no cuts:
    # a0_eff/a0 = y/(1+y), y = sqrt(1+a0/gbar)  (a0-line truth)
    pred, pred2 = [], []
    for r in rows:
        P = rotmod(r["name"])
        gbar, gobs = gbar_gobs(P)
        a = (gbar / A0) * (gobs / gbar) * (gobs / gbar - 1.0)
        SB = P[:, 6] + P[:, 7]
        m = (a > 0) & (SB > 0)
        if m.sum() < NMIN or np.log10(SB[m]).std(ddof=1) < SBSIG_MIN:
            continue
        u = gbar[m] / A0
        y = np.sqrt(1 + 1 / u)
        f = y / (1 + y)
        pred.append(np.polyfit(np.log10(SB[m]), np.log10(f), 1)[0])
        uu = gbar[m] / A0                       # simple-mu truth
        f2 = np.log10(1 + 1 / uu)
        pred2.append(np.polyfit(np.log10(SB[m]), f2, 1)[0])
    out["analytic_geometry"] = dict(
        a0line_mean=float(np.mean(pred)), a0line_se=float(np.std(pred, ddof=1) / np.sqrt(len(pred))),
        a0line_sd=float(np.std(pred, ddof=1)), n=int(len(pred)),
        a0line_median=float(np.median(pred)),
        simplemu_mean=float(np.mean(pred2)),
        simplemu_se=float(np.std(pred2, ddof=1) / np.sqrt(len(pred2))),
        corr_with_observed_slope=float(np.corrcoef(pred, S)[0, 1]),
        note=("no-noise, no-cut OLS of log10(a0_eff/a0) on log10 SB with a0_eff evaluated "
              "on the TRUE law, i.e. exactly what the estimator's algebra manufactures"))

    json.dump(out, open(os.path.join(HERE, "r7_zoo.json"), "w"), indent=1, default=float)

    print(json.dumps({k: out[k] for k in ("baseline", "reproduction")}, indent=1))
    print("\nCUTS", json.dumps(out["point_cuts"], indent=1))
    print("\nCUT ABLATION", json.dumps(out["cut_ablation_real"], indent=1))
    print("\nSTRUCTURE", json.dumps(out["structure"], indent=1))
    print("\nANALYTIC", json.dumps(out["analytic_geometry"], indent=1))


if __name__ == "__main__":
    main()

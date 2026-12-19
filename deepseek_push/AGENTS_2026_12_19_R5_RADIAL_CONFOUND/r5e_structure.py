#!/usr/bin/env python3
"""R5e — CONFOUND STRUCTURE: is the SBeff slope a sampling-radius effect?

Tests, in increasing order of model-independence:
  (1) common-radius interpolation: evaluate every galaxy's log10 a0_eff(log10 R) at a
      FIXED radius (absolute, and in units of Rdisk / Reff) and regress on log SBeff.
      A sampling-radius confound demands that this slope be ~0 at every R.
      The same statistic is computed on the null catalog (constant a0 + real eV) so the
      estimator's own small-radius bias can be subtracted.
  (2) joint regression with an interaction: la_med ~ lsb + w + lsb*w  (w = rmed-<rmed>).
      A single lever requires the interaction to vanish.
  (3) SBeff slope WITHIN rmed quintiles and the la-vs-rmed slope WITHIN SBeff quintiles.
  (4) matched pairs: galaxies matched in log SBeff (+-0.15 dex) but differing in rmed by
      at least 0.4 dex; difference of la_med.  No model at all.
  (5) predictor horse race: SBeff vs log Mb / log Reff / log Rdisk / rmed / T / fg.
  (6) the D1 statistic re-done two ways (points-weighted fixed effect vs per-galaxy mean).
Information only; no gate word; footings never pooled.
"""
import json

import numpy as np
from scipy import stats

import r5lib as L

OUT = {}
rng = np.random.default_rng(20261219)


def main():
    mst, rec, names = L.load_baseline()
    rows = L.build_sample(nmin=4)
    C = L.curve_rows()
    lsb = np.log10(L.arr(rows, "SBeff"))
    rmed = L.arr(rows, "rmed")
    la = L.arr(rows, "la_med")
    lao = L.arr(rows, "la_outer")
    sR = L.arr(rows, "sR")
    def safe_log(v):
        v = np.asarray(v, float).copy()
        v[~(v > 0)] = np.nan
        return np.log10(v)

    lmb = safe_log(L.arr(rows, "Mb"))
    lreff = safe_log(L.arr(rows, "Reff"))
    lrd = safe_log(L.arr(rows, "Rdisk"))
    lro = safe_log(L.arr(rows, "router"))
    T = L.arr(rows, "T")
    fg = L.arr(rows, "fg")

    # ---------------- (1) common radius ----------------
    abs_grid = (0.3, 0.5, 0.8, 1.2, 1.6, 2.0, 3.0, 5.0, 8.0, 12.0)
    frac_grid = (0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0)
    res = {"abs": {}, "rd": {}, "reff": {}}
    for mode, grid, lab in (("abs", abs_grid, "abs"), ("rd", frac_grid, "rd"),
                            ("reff", frac_grid, "reff")):
        for x in grid:
            x0 = np.log10(x) if mode == "abs" else np.log10(x)
            d = L.fixed_r_slope(C, x0, mode)
            res[lab]["%g" % x] = d
        print("(%s) common-radius SBeff slopes:" % lab,
              {k: (round(v["slope"], 3) if np.isfinite(v["slope"]) else None, v["n"])
               for k, v in res[lab].items()})
    # null the same statistic
    null = {"abs": {}, "rd": {}, "reff": {}}
    for mode, grid, lab in (("abs", abs_grid, "abs"), ("rd", frac_grid, "rd"),
                            ("reff", frac_grid, "reff")):
        for x in grid:
            vals = []
            for t in range(40):
                rr = L.synthetic_rows(gen=lambda d: d["gbar"],
                                      noise=1.0, rng=np.random.default_rng(500 + t))
                vals.append(L.fixed_r_slope(rr, np.log10(x), mode)["slope"])
            vals = np.array([v for v in vals if np.isfinite(v)])
            null[lab]["%g" % x] = dict(mean=float(vals.mean()), sd=float(vals.std(ddof=1)))
        print("(%s) null common-radius slopes:" % lab,
              {k: round(v["mean"], 3) for k, v in null[lab].items()})
    for lab in ("abs", "rd", "reff"):
        for x, d in res[lab].items():
            d["null_mean"] = null[lab][x]["mean"]
            d["null_sd"] = null[lab][x]["sd"]
            d["excess"] = d["slope"] - d["null_mean"]
            d["excess_se"] = float(np.hypot(d["se"], null[lab][x]["sd"]))
    OUT["common_radius"] = dict(data=res, null=null)

    # ---------------- (2) interaction regression ----------------
    # both regressors centred: then beta is the SBeff slope AT the mean radius and
    # gamma is the radius lever AT the mean SBeff.
    w = rmed - rmed.mean()
    lc = lsb - lsb.mean()
    b, se, r2 = L.wls_multi([lc, w, lc * w], la)
    OUT["interaction"] = dict(coef_0=float(b[0]), se_0=float(se[0]),
                              beta_sb=float(b[1]), se_sb=float(se[1]),
                              gamma_w=float(b[2]), se_w=float(se[2]),
                              delta_int=float(b[3]), se_int=float(se[3]), r2=r2,
                              lsb_mean=float(lsb.mean()), rmed_mean=float(rmed.mean()))
    print("(2) la_med ~ lsb_c + w + lsb_c*w: beta %+.4f+-%.4f  gamma %+.4f+-%.4f  delta %+.4f+-%.4f"
          % (b[1], se[1], b[2], se[2], b[3], se[3]))
    # the radial reading in its strongest form: "a0_eff has a universal radial profile"
    # then the between-galaxy lever must equal the within-galaxy slope.
    lever = b[2]; lever_se = se[2]
    OUT["universal_fR_test"] = dict(
        within_slope=float(sR.mean()), within_se=float(sR.std(ddof=1) / np.sqrt(len(sR))),
        between_lever=float(lever), between_se=float(lever_se),
        diff=float(sR.mean() - lever),
        se_diff=float(np.hypot(sR.std(ddof=1) / np.sqrt(len(sR)), lever_se)))
    print("   universal-f(R) test: within %+.3f+-%.3f vs between %+.3f+-%.3f -> diff %+.3f+-%.3f (%.1f sigma)"
          % (sR.mean(), sR.std(ddof=1) / np.sqrt(len(sR)), lever, lever_se,
             sR.mean() - lever, np.hypot(sR.std(ddof=1) / np.sqrt(len(sR)), lever_se),
             (sR.mean() - lever) / np.hypot(sR.std(ddof=1) / np.sqrt(len(sR)), lever_se)))
    # lever implied by R4: slope_med - slope_corr = gamma_implied * slope(w on lsb)
    s_w_lsb, se_w_lsb = L.ols(lsb, w)
    s_raw, se_raw = L.ols(lsb, la)
    s_corr, se_corr = L.ols(lsb, la - sR * w)
    gamma_implied = (s_raw - s_corr) / s_w_lsb
    OUT["implied_lever"] = dict(slope_w_on_lsb=s_w_lsb, se_w_on_lsb=se_w_lsb,
                                collapse=s_raw - s_corr, gamma_implied=float(gamma_implied),
                                mean_sR=float(sR.mean()), se_mean_sR=float(sR.std(ddof=1) / np.sqrt(len(sR))))
    print("   implied lever gamma = %.3f (mean sR %.3f+-%.3f);  slope(w~lsb) %.3f"
          % (gamma_implied, sR.mean(), sR.std(ddof=1) / np.sqrt(len(sR)), s_w_lsb))

    # ---------------- (3) bins ----------------
    q = np.quantile(rmed, [0, .2, .4, .6, .8, 1.0])
    bins = []
    for i in range(5):
        m = (rmed >= q[i]) & ((rmed < q[i + 1]) if i < 4 else (rmed <= q[i + 1]))
        s, se_ = L.ols(lsb[m], la[m])
        bins.append(dict(rmed_lo=float(q[i]), rmed_hi=float(q[i + 1]), n=int(m.sum()),
                         slope=s, se=se_, mean_la=float(la[m].mean()),
                         mean_lsb=float(lsb[m].mean()), mean_rmed=float(rmed[m].mean())))
    wb = np.array([b_["slope"] for b_ in bins]); wse = np.array([b_["se"] for b_ in bins])
    n_ = np.array([b_["n"] for b_ in bins], float)
    OUT["sbeff_slope_within_rmed_bins"] = dict(
        bins=bins, equal_weight_mean=float(wb.mean()),
        equal_weight_se=float(np.sqrt((wse ** 2).sum()) / len(wb)),
        n_weighted_mean=float((wb * n_).sum() / n_.sum()))
    print("(3a) SBeff slope within rmed quintiles:",
          [round(x, 3) for x in wb], "equal-weight mean %+.3f+-%.3f"
          % (wb.mean(), np.sqrt((wse ** 2).sum()) / len(wb)))

    q2 = np.quantile(lsb, [0, .2, .4, .6, .8, 1.0])
    bins2 = []
    for i in range(5):
        m = (lsb >= q2[i]) & ((lsb < q2[i + 1]) if i < 4 else (lsb <= q2[i + 1]))
        s, se_ = L.ols(w[m], la[m])
        bins2.append(dict(lsb_lo=float(q2[i]), lsb_hi=float(q2[i + 1]), n=int(m.sum()),
                          slope_rmed=s, se=se_, mean_lsb=float(lsb[m].mean())))
    OUT["la_vs_rmed_within_sbeff_bins"] = bins2
    print("(3b) la_med vs (rmed-<rmed>) within SBeff quintiles:",
          [round(b_["slope_rmed"], 3) for b_ in bins2])

    # ---------------- (4) matched pairs ----------------
    pairs = []
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            if abs(lsb[i] - lsb[j]) > 0.15:
                continue
            if abs(rmed[i] - rmed[j]) < 0.40:
                continue
            pairs.append((i, j, la[i] - la[j], rmed[i] - rmed[j]))
    if pairs:
        d_la = np.array([p[2] for p in pairs])
        d_r = np.array([p[3] for p in pairs])
        # orient so that d_r > 0
        flip = d_r < 0
        d_la[flip] *= -1
        d_r = np.abs(d_r)
        s, se_ = L.ols(d_r, d_la)
        tt = stats.ttest_1samp(d_la, 0.0)
        OUT["matched_pairs"] = dict(n_pairs=len(pairs),
                                    mean_dla=float(d_la.mean()),
                                    se_dla=float(d_la.std(ddof=1) / np.sqrt(len(d_la))),
                                    t=float(tt.statistic), p=float(tt.pvalue),
                                    slope_on_drmed=s, se_slope=se_,
                                    mean_dr=float(d_r.mean()))
        print("(4) matched pairs (|dlsb|<0.15, |drmed|>0.4): n %d  <dla> %+.3f+-%.3f (t %.2f)"
              % (len(pairs), d_la.mean(), d_la.std(ddof=1) / np.sqrt(len(d_la)), tt.statistic))

    # ---------------- (5) predictor horse race ----------------
    preds = dict(logSBeff=lsb, logMb=lmb, logReff=lreff, logRdisk=lrd, logrmed=np.log10(rmed),
                 logRouter=lro, T=T, fg=fg)
    alone, joint, joint_with_sb = {}, {}, {}
    for k, v in preds.items():
        ok = np.isfinite(v)
        s, se_ = L.ols(v[ok], la[ok])
        alone[k] = dict(slope=s, se=se_, r=float(np.corrcoef(v[ok], la[ok])[0, 1]), n=int(ok.sum()))
        if k != "logSBeff":
            ok2 = ok & np.isfinite(lsb)
            b, se, r2 = L.wls_multi([lsb[ok2], v[ok2]], la[ok2])
            joint_with_sb[k] = dict(beta_sb=float(b[1]), se_sb=float(se[1]),
                                    beta_other=float(b[2]), se_other=float(se[2]), r2=r2)
    for a in ("logMb", "logReff", "logRdisk", "logrmed"):
        for c in ("logMb", "logReff", "logRdisk"):
            if a < c:
                ok = np.isfinite(preds[a]) & np.isfinite(preds[c])
                b, se, r2 = L.wls_multi([preds[a][ok], preds[c][ok]], la[ok])
                joint[a + "+" + c] = dict(r2=r2)
    OUT["predictors"] = dict(alone=alone, joint_with_sbeff=joint_with_sb, joint_pairs=joint)
    print("(5) predictors alone:", {k: (round(v["slope"], 3), round(v["se"], 3))
                                    for k, v in alone.items()})
    print("    with logSBeff held:", {k: (round(v["beta_sb"], 3), round(v["beta_other"], 3))
                                      for k, v in joint_with_sb.items()})

    # ---------------- (6) D1 statistic, two weightings ----------------
    # within-galaxy slope of la on log(SBdisk+SBbul), pooled fixed effect vs per-galaxy mean
    xs, ys, gid = [], [], []
    per = []
    for k, g in enumerate(names):
        P = L.read_points(g)
        if P is None:
            continue
        R, Vo, eV, Vg, Vd, Vb, SBd, SBb = P.T
        a = L.a0eff(L.gobss(R, Vo), L.gbars(R, Vg, Vd, Vb))
        SB = SBd + SBb
        m = (a > 0) & (R > 0) & (SB > 0) & np.isfinite(a)
        if m.sum() < 4:
            continue
        x = np.log10(SB[m]); y = np.log10(a[m])
        per.append(L.ols(x, y)[0])
        xs.append(x); ys.append(y); gid.append(np.full(len(x), k))
    x = np.concatenate(xs); y = np.concatenate(ys); g = np.concatenate(gid)
    mu_x = np.array([x[g == k].mean() for k in np.unique(g)])
    mu_y = np.array([y[g == k].mean() for k in np.unique(g)])
    xd = x - mu_x[np.searchsorted(np.unique(g), g)]
    yd = y - mu_y[np.searchsorted(np.unique(g), g)]
    pooled = float((xd * yd).sum() / (xd * xd).sum())
    se_pooled = float(np.sqrt(((yd - pooled * xd) ** 2).sum() / (len(xd) - np.unique(g).size - 1)
                              / (xd * xd).sum()))
    per = np.array(per)
    OUT["d1_weighting"] = dict(n_gal=int(len(per)), n_pts=int(len(x)),
                               pooled_fixed_effect=pooled, se_pooled=se_pooled,
                               per_galaxy_mean=float(per.mean()),
                               per_galaxy_se=float(per.std(ddof=1) / np.sqrt(len(per))),
                               per_galaxy_median=float(np.median(per)))
    print("(6) D1 slope: pooled fixed effect %+.4f+-%.4f (n %d pts) vs per-galaxy mean %+.4f+-%.4f (n %d)"
          % (pooled, se_pooled, len(x), per.mean(), per.std(ddof=1) / np.sqrt(len(per)), len(per)))

    # ---------------- extra: absolute vs fractional within-galaxy slope ----------------
    sa = L.per_galaxy_slope(C, "abs")
    sf = L.per_galaxy_slope(C, "rd")
    OUT["sR_abs_vs_frac"] = dict(abs_mean=float(np.nanmean(sa)), abs_sd=float(np.nanstd(sa, ddof=1)),
                                 frac_mean=float(np.nanmean(sf)), frac_sd=float(np.nanstd(sf, ddof=1)),
                                 corr=float(np.corrcoef(sa, sf)[0, 1]), n=int(len(sa)))
    print("   sR absolute %+.3f (sd %.3f) vs fractional R/Rdisk %+.3f (sd %.3f), corr %.2f"
          % (np.nanmean(sa), np.nanstd(sa, ddof=1), np.nanmean(sf), np.nanstd(sf, ddof=1),
             np.corrcoef(sa, sf)[0, 1]))

    json.dump(OUT, open("r5e_structure.json", "w"), indent=1)


if __name__ == "__main__":
    main()

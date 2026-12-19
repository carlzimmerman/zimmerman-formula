#!/usr/bin/env python3
"""r8b — single-predictor horse race on both estimators.

For every candidate: OLS slope +- se, r, R^2, p, AIC/BIC (same n, same y -> comparable),
rank stability under leave-one-out and under the bootstrap, and the two-dependent-
correlations (Williams) test for SBeff vs T.

Predictors are split into
  PHYS   external physical variables (the carrier candidates)
  NUIS   nuisance/diagnostic variables (data quality, inclination, distance) - reported,
         never allowed to win the "carrier" title
  ALIAS  the estimator's own ingredients (g_obs, g_bar): a correlation there is algebra,
         not a carrier.
"""
import numpy as np
from scipy import stats

import r8lib as R

PHYS = ["T", "logSBeff", "logSBdisk", "logMb", "logReff", "logRdisk", "logVflat",
        "fg", "logMHI", "logRHI", "logL36", "logMHIoL", "logReffRd", "logrouter",
        "logrmed"]
NUIS = ["Q", "Inc", "logD"]
ALIAS = ["logVobs", "loggbar"]

YS = ["la_rec", "la_med"]


def aic_bic(rss, n, k):
    return n * np.log(rss / n) + 2 * (k + 1), n * np.log(rss / n) + (k + 1) * np.log(n)


def williams(r_yx1, r_yx2, r_x1x2, n):
    """H0: rho_yx1 == rho_yx2 for dependent correlations sharing y (Williams 1959)."""
    detR = (1.0 - r_yx1 ** 2 - r_yx2 ** 2 - r_x1x2 ** 2
            + 2.0 * r_yx1 * r_yx2 * r_x1x2)
    num = (r_yx1 - r_yx2) * np.sqrt((n - 1) * (1.0 + r_x1x2))
    den = np.sqrt(2.0 * ((n - 1) / (n - 3)) * abs(detR)
                  + ((r_yx1 + r_yx2) ** 2 / 4.0) * (1.0 - r_x1x2) ** 3)
    t = num / den
    p = 2 * stats.t.sf(abs(t), n - 3)
    return float(t), float(p)


def cat_model(y, tv, min_n=3):
    """categorical T model (levels with >= min_n galaxies; the rest pooled)."""
    tv = np.asarray(tv, float)
    y = np.asarray(y, float)
    lv, cnt = np.unique(tv, return_counts=True)
    keep = [l for l, c in zip(lv, cnt) if c >= min_n]
    z = np.where(np.isin(tv, keep), tv, keep[0])
    cols = [(z == l).astype(float) for l in keep[1:]]
    m = R.ols_multi(cols, y, names=[str(int(l)) for l in keep[1:]])
    m["levels"] = [int(l) for l in keep]
    return m


def main():
    rows = R.build_table(nmin=2)
    n = len(rows)
    out = dict(n=n, groups=dict(PHYS=PHYS, NUIS=NUIS, ALIAS=ALIAS), single={}, ranks={},
               cat={}, williams={}, loo={}, boot={})

    for yk in YS:
        y = R.arr(rows, yk)
        tab = {}
        for k in PHYS + NUIS + ALIAS:
            x = R.arr(rows, k)
            s = R.ols_full(x, y)
            a, b = aic_bic(s["rss"], s["n"], 2) if np.isfinite(s["rss"]) else (np.nan, np.nan)
            rho, prho = R.spearman(x, y)
            s.update(aic=a, bic=b, spearman=rho, p_spearman=prho,
                     group=("PHYS" if k in PHYS else "NUIS" if k in NUIS else "ALIAS"))
            tab[k] = s
        out["single"][yk] = tab

        # ---- AIC ranking, complete-n=153 PHYSICAL predictors only (comparability) ----
        full = [k for k in tab if tab[k]["n"] == n]
        phys = [k for k in PHYS if tab[k]["n"] == n]
        best = min(tab[k]["aic"] for k in phys)
        b0 = min(tab[k]["bic"] for k in phys)
        for k in full:
            tab[k]["daic"] = tab[k]["aic"] - best
            tab[k]["dbic"] = tab[k]["bic"] - b0
        w = np.array([np.exp(-0.5 * tab[k]["daic"]) for k in phys])
        w = w / w.sum()
        for k, wi in zip(phys, w):
            tab[k]["akaike_w"] = float(wi)
        best_phys = min((k for k in phys), key=lambda k: tab[k]["aic"])
        print("best physical single predictor (%s): %s  R2 %.4f  dAIC(vs Q) %+0.2f"
              % (yk, best_phys, tab[best_phys]["r2"], tab["Q"]["daic"]))

        # ---- leave-one-out rank stability (physical predictors only) ----
        loo_r2 = {k: np.empty(n) for k in phys}
        for i in range(n):
            keep = np.ones(n, bool)
            keep[i] = False
            yi = y[keep]
            for k in phys:
                xi = R.arr(rows, k)[keep]
                m = np.isfinite(xi)
                r = np.corrcoef(xi[m], yi[m])[0, 1]
                loo_r2[k][i] = r * r
        top_loo = {k: int(sum(int(np.argmax([loo_r2[j][ii] for j in phys])) == phys.index(k)
                              for ii in range(n)))
                   for k in phys}
        out["loo"][yk] = dict(win_counts=top_loo,
                              r2_loo={k: [float(loo_r2[k].min()), float(loo_r2[k].max())]
                                      for k in phys})

        # ---- bootstrap rank stability (physical predictors only) ----
        rng = np.random.default_rng(11)
        B = 2000
        rank_counts = {k: 0 for k in phys}
        d_r2 = []  # r2(SBeff) - r2(T)
        for b in range(B):
            idx = rng.integers(0, n, n)
            yy = y[idx]
            vals = {}
            for k in phys:
                xx = R.arr(rows, k)[idx]
                m = np.isfinite(xx)
                if m.sum() < 20 or xx[m].std() == 0:
                    vals[k] = -np.inf
                    continue
                r = np.corrcoef(xx[m], yy[m])[0, 1]
                vals[k] = r * r
            rank_counts[max(vals, key=vals.get)] += 1
            if np.isfinite(vals.get("logSBeff", -np.inf)) and np.isfinite(vals.get("T", -np.inf)):
                d_r2.append(vals["logSBeff"] - vals["T"])
        out["boot"][yk] = dict(B=B, win_counts=rank_counts,
                               dr2_sbeff_minus_T=dict(
                                   mean=float(np.mean(d_r2)),
                                   lo=float(np.percentile(d_r2, 2.5)),
                                   hi=float(np.percentile(d_r2, 97.5)),
                                   p_neg=float(np.mean(np.array(d_r2) < 0))))

        # ---- categorical T and quadratic SBeff ----
        cm = cat_model(y, R.arr(rows, "T"))
        lin = R.ols_multi([R.arr(rows, "T")], y)
        q = R.ols_multi([R.arr(rows, "logSBeff"),
                         (R.arr(rows, "logSBeff") - np.mean(R.arr(rows, "logSBeff"))) ** 2], y)
        out["cat"][yk] = dict(cat_T=dict(r2=cm["r2"], aic=cm["aic"], bic=cm["bic"],
                                        dof=cm["dof"], levels=cm["levels"],
                                        coefs=cm["coefs"][1:], ses=cm["ses"][1:]),
                              lin_T=dict(r2=lin["r2"], aic=lin["aic"], bic=lin["bic"]),
                              quad_SB=dict(r2=q["r2"], aic=q["aic"], bic=q["bic"],
                                           coefs=q["coefs"][1:], ses=q["ses"][1:]))

        # ---- Williams test SBeff vs T ----
        x1, x2 = R.arr(rows, "logSBeff"), R.arr(rows, "T")
        r1 = np.corrcoef(x1, y)[0, 1]
        r2 = np.corrcoef(x2, y)[0, 1]
        r12 = np.corrcoef(x1, x2)[0, 1]
        t, p = williams(r1, r2, r12, n)
        out["williams"][yk] = dict(r_sbeff=float(r1), r_T=float(r2), r_12=float(r12),
                                   t=t, p=p, df=n - 3)

        # ---- print ----
        print("\n================ %s (sd %.3f dex) ================" % (yk, y.std(ddof=1)))
        print("%-12s %3s %8s %8s %6s %6s %5s %8s %7s %6s %5s"
              % ("predictor", "n", "slope", "se", "z", "r", "r2", "dAIC", "dBIC", "rho_s", "w"))
        for k in sorted(phys, key=lambda k: tab[k]["aic"]):
            s = tab[k]
            print("%-12s %3d %+8.4f %8.4f %+6.2f %+6.3f %5.3f %8.2f %7.2f %+6.3f %5.3f"
                  % (k, s["n"], s["slope"], s["se"], s["slope"] / s["se"], s["r"], s["r2"],
                     s["daic"], s["dbic"], s["spearman"], s["akaike_w"]))
        for grp in ["NUIS", "ALIAS"]:
            print("-- %s (not carrier candidates) --" % grp)
            for k in sorted([k for k in tab if tab[k]["group"] == grp], key=lambda k: tab[k]["aic"]):
                s = tab[k]
                print("%-12s %3d %+8.4f %8.4f %+6.2f %+6.3f %5.3f %8.2f"
                      % (k, s["n"], s["slope"], s["se"], s["slope"] / s["se"], s["r"],
                         s["r2"], s["daic"]))
        print("-- n<153 (own-sample AIC, not comparable) --")
        for k in [k for k in tab if tab[k]["n"] < n]:
            s = tab[k]
            print("%-12s %3d %+8.4f %8.4f %+6.2f %+6.3f %5.3f   (aic %.1f)"
                  % (k, s["n"], s["slope"], s["se"], s["slope"] / s["se"], s["r"], s["r2"],
                     s["aic"]))
        print("-- bootstrap winner counts (B=%d): %s" % (B, rank_counts))
        print("-- LOO winner counts: %s" % top_loo)
        print("-- dR2(SBeff - T): %.4f [%.4f, %.4f]  P(<0)=%.3f"
              % (np.mean(d_r2), np.percentile(d_r2, 2.5), np.percentile(d_r2, 97.5),
                 np.mean(np.array(d_r2) < 0)))
        print("-- Williams (SBeff vs T): t=%+.2f p=%.4f" % (t, p))
        c = out["cat"][yk]
        print("-- cat(T): r2 %.3f aic %.1f (df %d) | lin T r2 %.3f aic %.1f | quad SBeff r2 %.3f aic %.1f"
              % (c["cat_T"]["r2"], c["cat_T"]["aic"], c["cat_T"]["dof"],
                 c["lin_T"]["r2"], c["lin_T"]["aic"], c["quad_SB"]["r2"], c["quad_SB"]["aic"]))

    R.save(R.clean(out), "r8b_single.json")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""r8d — the binned curves, the within/between decomposition, and the quality-flag check.

Answers three questions the single-predictor table cannot:
  (1) is the T reading monotone, and how big is it bin by bin?
  (2) after removing the type axis, does surface brightness still track la (and vice versa)?
  (3) how much of the median-over-radii reading is the SPARC quality flag?
"""
import numpy as np
from scipy import stats

import r8lib as R
import r8c_pairs as C

YS = ["la_rec", "la_med"]


def g(rows, k):
    return R.arr(rows, k)


def bin_table(rows, key, edges, y, w=None):
    x = g(rows, key)
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (x >= lo) & (x < hi) if hi < edges[-1] else (x >= lo) & (x <= hi)
        if m.sum() == 0:
            continue
        yy = y[m]
        out.append(dict(lo=lo, hi=hi, n=int(m.sum()), mean=float(yy.mean()),
                        se=float(yy.std(ddof=1) / np.sqrt(m.sum())) if m.sum() > 1 else np.nan,
                        sd=float(yy.std(ddof=1)) if m.sum() > 1 else np.nan))
    return out


def demeaning_slope(y, x, grp):
    """pooled within-group slope of y on x (group means removed), and its se."""
    y = np.asarray(y, float); x = np.asarray(x, float); grp = np.asarray(grp)
    ry = np.empty_like(y); rx = np.empty_like(x)
    L = np.unique(grp)
    for l in L:
        m = grp == l
        ry[m] = y[m] - y[m].mean()
        rx[m] = x[m] - x[m].mean()
    m = np.isfinite(ry) & np.isfinite(rx)
    ry, rx = ry[m], rx[m]
    sxx = (rx ** 2).sum()
    b = (rx * ry).sum() / sxx
    res = ry - b * rx
    dof = len(ry) - len(L) - 1
    s2 = (res ** 2).sum() / dof
    se = np.sqrt(s2 / sxx)
    return float(b), float(se), int(len(ry)), int(len(L))


def qbin(rows, key, edges, y, q):
    """bin means split by Q."""
    out = []
    x = g(rows, key)
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (x >= lo) & (x < hi) if hi < edges[-1] else (x >= lo) & (x <= hi)
        row = dict(lo=lo, hi=hi)
        for qq in (1, 2):
            mm = m & (q == qq)
            row["n%d" % qq] = int(mm.sum())
            row["m%d" % qq] = float(y[mm].mean()) if mm.sum() else np.nan
        out.append(row)
    return out


def main():
    rows = R.build_table(nmin=2)
    n = len(rows)
    out = dict(n=n, tbin={}, sbbin={}, within={}, qual={}, drops={}, implied={})

    T = g(rows, "T")
    Q = g(rows, "Q")
    SB = g(rows, "logSBeff")

    # ------------------------------------------------------------- T bins
    edges = [-0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5, 9.5, 10.5, 11.5]
    print("=== T bins ===")
    print(" T   n   la_rec(mean+-se)      la_med(mean+-se)    <logSBeff>  <logMb>  Q=2 frac")
    for yk in YS:
        out["tbin"][yk] = bin_table(rows, "T", edges, g(rows, yk))
    for i, b in enumerate(out["tbin"]["la_rec"]):
        lo, hi = b["lo"], b["hi"]
        m = (T > lo) & (T <= hi)
        print("%2d %3d  %+0.3f +- %0.3f      %+0.3f +- %0.3f     %+0.2f     %+0.2f    %.2f"
              % (int(round(lo + 0.5)), b["n"], b["mean"], b["se"],
                 out["tbin"]["la_med"][i]["mean"], out["tbin"]["la_med"][i]["se"],
                 SB[m].mean(), g(rows, "logMb")[m].mean(), (Q[m] == 2).mean()))

    # implied slope: b_T should equal b_SBeff * dSBeff/dT if one axis
    cST = np.polyfit(T, SB, 1)[0]
    for yk in YS:
        sT = R.ols_full(T, g(rows, yk))
        sS = R.ols_full(SB, g(rows, yk))
        out["implied"][yk] = dict(b_T=sT["slope"], se_T=sT["se"], b_SB=sS["slope"],
                                  se_SB=sS["se"], dSBdT=float(cST),
                                  b_T_predicted_from_SB=float(sS["slope"] * cST))
        print("%-7s b_T %+0.4f+-%0.4f | b_SB*dSBeff/dT = %+0.4f*%+0.3f = %+0.4f"
              % (yk, sT["slope"], sT["se"], sS["slope"], cST, sS["slope"] * cST))

    # isotonic with effective dof
    print("\n=== isotonic (monotone non-increasing) T fit, with effective dof ===")
    for yk in YS:
        y = g(rows, yk)
        fitv = C.pava(T, y)
        blocks = np.unique(np.round(fitv, 10)).size
        rss = ((y - fitv) ** 2).sum()
        tss = ((y - y.mean()) ** 2).sum()
        r2 = 1 - rss / tss
        aic = n * np.log(rss / n) + 2 * (blocks + 1)
        lin = R.ols_full(T, y)
        aic_lin = n * np.log(lin["rss"] / n) + 2 * 3
        print("  %-7s blocks %2d  R2 %.4f  AIC %8.2f  (linear T: R2 %.4f AIC %8.2f)"
              % (yk, blocks, r2, aic, lin["r2"], aic_lin))
        out.setdefault("iso", {})[yk] = dict(blocks=int(blocks), r2=float(r2), aic=float(aic))

    # ------------------------------------------------------- SBeff quintiles
    print("\n=== SBeff quintiles ===")
    qs = np.quantile(SB, [0, .2, .4, .6, .8, 1.0])
    qs[0] -= 1e-9; qs[-1] += 1e-9
    print("  logSBeff range      la_rec            la_med        n   Q=2 frac")
    rec = bin_table(rows, "logSBeff", qs, g(rows, "la_rec"))
    med = bin_table(rows, "logSBeff", qs, g(rows, "la_med"))
    for a, b in zip(rec, med):
        m = (SB >= a["lo"]) & (SB <= a["hi"])
        print("  %.2f-%.2f  %+0.3f+-%0.3f   %+0.3f+-%0.3f  %3d   %.2f"
              % (a["lo"], a["hi"], a["mean"], a["se"], b["mean"], b["se"], a["n"],
                 (Q[m] == 2).mean()))
    out["sbbin"] = dict(edges=[float(v) for v in qs], rec=rec, med=med)

    # --------------------------------------------- within / between slopes
    print("\n=== within-type and within-SBeff-quintile slopes ===")
    qT = np.digitize(SB, np.quantile(SB, [.2, .4, .6, .8]))
    for yk in YS:
        y = g(rows, yk)
        b, se, nn, nl = demeaning_slope(y, SB, T)
        b2, se2, _, _ = demeaning_slope(y, T, qT)
        sb_raw = R.ols_full(SB, y)
        t_raw = R.ols_full(T, y)
        print("  %-7s SBeff: raw %+0.4f+-%0.4f | within-T %+0.4f+-%0.4f (%d types)"
              % (yk, sb_raw["slope"], sb_raw["se"], b, se, nl))
        print("  %-7s T    : raw %+0.4f+-%0.4f | within-SBeff-quintile %+0.4f+-%0.4f"
              % (yk, t_raw["slope"], t_raw["se"], b2, se2))
        out["within"][yk] = dict(sb_raw=[sb_raw["slope"], sb_raw["se"]],
                                 sb_withinT=[b, se], t_raw=[t_raw["slope"], t_raw["se"]],
                                 t_withinSB=[b2, se2])

    # ------------------------------------------------------- quality flag
    print("\n=== quality flag ===")
    for qq in (1, 2):
        m = Q == qq
        line = "  Q=%d n=%3d  <T> %4.1f  <logSBeff> %.2f " % (qq, m.sum(), T[m].mean(), SB[m].mean())
        for yk in YS:
            y = g(rows, yk)[m]
            line += " | %s %+0.3f+-%0.3f" % (yk, y.mean(), y.std(ddof=1) / np.sqrt(m.sum()))
        print(line)
    for yk in YS:
        y = g(rows, yk)
        s = R.ols_full(Q, y)
        print("  %-7s ~ Q: %+0.4f +- %0.4f  (z %+0.2f)  r2 %.3f"
              % (yk, s["slope"], s["se"], s["slope"] / s["se"], s["r2"]))
    print("  Q within T bins (fraction Q=2):",
          ["%d:%.2f" % (int(l), (Q[T == l] == 2).mean()) for l in np.unique(T)])
    # slopes within Q==1 only
    print("\n  --- slopes on Q==1 and Q==2 subsets ---")
    for yk in YS:
        for qq in (1, 2):
            m = Q == qq
            a = R.ols_full(SB[m], g(rows, yk)[m])
            b = R.ols_full(T[m], g(rows, yk)[m])
            print("  %-7s Q=%d n=%3d  SBeff %+0.4f+-%0.4f (z%+0.2f) | T %+0.4f+-%0.4f (z%+0.2f)"
                  % (yk, qq, m.sum(), a["slope"], a["se"], a["slope"] / a["se"],
                     b["slope"], b["se"], b["slope"] / b["se"]))
            out["qual"].setdefault(yk, {})["Q%d" % qq] = dict(
                n=int(m.sum()), sb=[a["slope"], a["se"]], t=[b["slope"], b["se"]])
    out["qual"]["qwithinT"] = [(int(l), float((Q[T == l] == 2).mean())) for l in np.unique(T)]

    # ------------------------------------------------------------- drops
    print("\n=== drop-the-tail table ===")
    cuts = {
        "none": np.ones(n, bool),
        "T<=9 (drop Sm/Im)": T <= 9,
        "T<=8": T <= 8,
        "T>=2 (drop S0/Sa)": T >= 2,
        "SBeff>lower quintile": SB > qs[1],
        "SBeff<upper quintile": SB < qs[-2],
        "Mb>lower quintile": g(rows, "logMb") > np.quantile(g(rows, "logMb"), .2),
    }
    for name, m in cuts.items():
        line = "  %-24s n=%3d " % (name, m.sum())
        for yk in YS:
            a = R.ols_full(SB[m], g(rows, yk)[m])
            b = R.ols_full(T[m], g(rows, yk)[m])
            line += "| %s: SB %+0.4f+-%0.4f T %+0.4f+-%0.4f " % (
                yk, a["slope"], a["se"], b["slope"], b["se"])
            out["drops"].setdefault(name, {})[yk] = dict(
                n=int(m.sum()), sb=[a["slope"], a["se"]], t=[b["slope"], b["se"]])
        print(line)

    # correlation of the two carriers inside the surviving subsets
    print("\n  corr(T, logSBeff) by subset:",
          {k: round(float(np.corrcoef(T[m], SB[m])[0, 1]), 3) for k, m in cuts.items()})

    R.save(R.clean(out), "r8d_bins.json")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""r8c — pairs, joint fits, collinearity, nested F, AIC/BIC model set, and the one-axis test.

Question: is there a second dimension?  If the candidates were separable, some pair would
beat both singles by a decisive margin and the partial coefficients would stay significant.
"""
import numpy as np
from scipy import stats

import r8lib as R

LEAD = ["logSBeff", "T", "logSBdisk", "logMb", "logMHI", "logrouter", "logL36"]
YS = ["la_rec", "la_med"]


def g(rows, k):
    return R.arr(rows, k)


def joint(rows, y, cols):
    m = R.ols_multi([g(rows, c) for c in cols], g(rows, y), names=cols)
    return m


def pava(x, y, w=None):
    """isotonic (non-increasing) fit of bin means; returns fitted values."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    w = np.ones(len(y)) if w is None else np.asarray(w, float)
    o = np.argsort(x)
    blocks = []                      # [value, weight, member indices]
    for i in o:
        blocks.append([y[i], w[i], [i]])
        while len(blocks) > 1 and blocks[-2][0] < blocks[-1][0]:
            v2, w2, i2 = blocks.pop()
            v1, w1, i1 = blocks.pop()
            nw = w1 + w2
            blocks.append([(v1 * w1 + v2 * w2) / nw, nw, i1 + i2])
    out = np.empty(len(y))
    for v, _w, ii in blocks:
        out[ii] = v
    return out


def main():
    rows = R.build_table(nmin=2)
    n = len(rows)
    out = dict(n=n, pairs={}, models={}, pc={}, nested=[])

    # ------------------------------------------------------------------ pairs
    print("=== pair matrix (joint coefficients, VIF) ===")
    for yk in YS:
        y = g(rows, yk)
        rows_out = {}
        print("\n--- %s ---" % yk)
        print("%-11s %-11s %8s %8s %8s %5s %7s" %
              ("var1", "var2", "b1+-se", "b2+-se", "r2", "VIF", "dAIC"))
        singles = {k: joint(rows, yk, [k]) for k in LEAD}
        aic_single_best = min(singles[k]["aic"] for k in LEAD)
        for i, a in enumerate(LEAD):
            for b in LEAD[i + 1:]:
                m = joint(rows, yk, [a, b])
                z1 = m["coefs"][1] / m["ses"][1]
                z2 = m["coefs"][2] / m["ses"][2]
                rows_out["%s+%s" % (a, b)] = dict(
                    b1=m["coefs"][1], se1=m["ses"][1], z1=float(z1),
                    b2=m["coefs"][2], se2=m["ses"][2], z2=float(z2),
                    r2=m["r2"], aic=m["aic"], vif=m["vif"],
                    daic_vs_best_single=m["aic"] - aic_single_best)
                print("%-11s %-11s %+7.4f %+7.4f %8.3f %5.1f %+7.2f   (z %+0.2f,%+0.2f)"
                      % (a, b, m["coefs"][1], m["coefs"][2], m["r2"], m["vif"][0],
                         m["aic"] - aic_single_best, z1, z2))
        out["pairs"][yk] = rows_out

    # ------------------------------------------------------- AIC model set
    print("\n=== model set (n=153, Gaussian AIC/BIC) ===")
    T = g(rows, "T")
    lab = np.zeros(n, int)
    for i, (lo, hi) in enumerate([(0, 2), (3, 5), (6, 8), (9, 9), (10, 11)]):
        lab[(T >= lo) & (T <= hi)] = i
    dums = [(lab == l).astype(float) for l in range(1, 5)]

    for yk in YS:
        ms = {}
        ms["null"] = R.ols_multi([], g(rows, yk))
        for k in ["logSBeff", "T", "logSBdisk", "logMb", "Q", "logrouter"]:
            ms[k] = joint(rows, yk, [k])
        ms["SBeff+T"] = joint(rows, yk, ["logSBeff", "T"])
        ms["SBeff+Mb"] = joint(rows, yk, ["logSBeff", "logMb"])
        ms["T+Mb"] = joint(rows, yk, ["T", "logMb"])
        ms["SBeff+Q"] = joint(rows, yk, ["logSBeff", "Q"])
        ms["T+Q"] = joint(rows, yk, ["T", "Q"])
        ms["SBeff+T+Q"] = joint(rows, yk, ["logSBeff", "T", "Q"])
        ms["SBeff+Mb+Q"] = joint(rows, yk, ["logSBeff", "logMb", "Q"])
        m = R.ols_multi(dums, g(rows, yk))
        ms["catT(5)"] = m
        m2 = R.ols_multi([g(rows, "logSBeff")] + dums, g(rows, yk))
        ms["SBeff+catT(5)"] = m2
        m3 = R.ols_multi([g(rows, "T"), (T - T.mean()) ** 2], g(rows, yk))
        ms["T+T^2"] = m3
        lsv = g(rows, "logSBeff")
        m4 = R.ols_multi([lsv, (lsv - lsv.mean()) ** 2], g(rows, yk))
        ms["SBeff+SBeff^2"] = m4
        best = min(v["aic"] for v in ms.values())
        b0 = min(v["bic"] for v in ms.values())
        print("\n--- %s ---" % yk)
        print("%-16s %5s %8s %7s %8s %8s" % ("model", "k", "R2", "dAIC", "dBIC", "RSS"))
        for k, v in sorted(ms.items(), key=lambda kv: kv[1]["aic"]):
            kk = len(v["coefs"])
            print("%-16s %5d %8.4f %+8.2f %+8.2f %8.2f"
                  % (k, kk, v["r2"], v["aic"] - best, v["bic"] - b0, v["rss"]))
            out["models"].setdefault(yk, {})[k] = dict(
                k=kk, r2=v["r2"], aic=v["aic"], bic=v["bic"], rss=v["rss"],
                daic=v["aic"] - best, coefs=v["coefs"], ses=v["ses"])
        # nested F tests
        print("nested F (df gain):")
        tests = [("logSBeff", "SBeff+T"), ("T", "SBeff+T"),
                 ("logSBeff", "SBeff+catT(5)"), ("catT(5)", "SBeff+catT(5)"),
                 ("SBeff+Mb", "SBeff+Mb+Q"), ("logSBeff", "SBeff+Q"),
                 ("T", "T+Q"), ("SBeff+T", "SBeff+T+Q"),
                 ("T", "T+T^2"), ("logSBeff", "SBeff+SBeff^2")]
        for a, b in tests:
            ma, mb = ms[a], ms[b]
            f = R.ftest(ma["rss"], mb["rss"], ma["dof"], mb["dof"])
            print("  %-14s -> %-16s F %6.2f  p %.4f  ddf %d  dR2 %+0.4f"
                  % (a, b, f["F"], f["p"], f["ddf"], mb["r2"] - ma["r2"]))
            out["nested"].append(dict(y=yk, m0=a, m1=b, F=f["F"], p=f["p"],
                                      ddf=f["ddf"], dr2=mb["r2"] - ma["r2"]))

    # ------------------------------------------------------------------ PC1
    print("\n=== one-axis test: PC1 of the standardised axis variables ===")
    ax = ["T", "logSBeff", "logSBdisk", "logMb", "logMHI", "logRHI", "logrouter",
          "logL36", "fg", "logRdisk", "logReff"]
    X = np.column_stack([g(rows, k) for k in ax])
    m = np.isfinite(X).all(axis=1)
    Z = (X[m] - X[m].mean(0)) / X[m].std(0, ddof=1)
    C = np.corrcoef(Z, rowvar=False)
    ev, evec = np.linalg.eigh(C)
    o = np.argsort(-ev)
    ev, evec = ev[o], evec[:, o]
    pc1 = evec[:, 0] * np.sign(evec[:, 0].sum())
    sc = Z @ pc1
    out["pc"] = dict(n=int(m.sum()), ev=[float(v) for v in ev],
                     frac=[float(v / ev.sum()) for v in ev],
                     loadings={k: float(v) for k, v in zip(ax, pc1)}, )
    print("n=%d  variance fractions: %s" % (m.sum(), np.round(ev / ev.sum(), 3)))
    print("PC1 loadings:", {k: round(v, 2) for k, v in zip(ax, pc1)})
    for yk in YS:
        yv = g(rows, yk)[m]
        s = R.ols_full(sc, yv)
        print("  %s ~ PC1: slope %+0.4f +- %0.4f (z %+0.2f) r2 %.3f"
              % (yk, s["slope"], s["se"], s["slope"] / s["se"], s["r2"]))
        out["pc"][yk] = dict(slope=s["slope"], se=s["se"], r2=s["r2"], n=s["n"])
    # PC1 vs the best single variables on the same complete-case sample
    for yk in YS:
        yv = g(rows, yk)[m]
        for k in ["logSBeff", "T", "logMb"]:
            s = R.ols_full(g(rows, k)[m], yv)
            print("  (same n) %s ~ %-10s slope %+0.4f +- %0.4f  r2 %.3f"
                  % (yk, k, s["slope"], s["se"], s["r2"]))

    # ------------------------------------------ isotonic / monotone T check
    print("\n=== monotone check: isotonic (non-increasing) fit of la on T ===")
    for yk in YS:
        yv = g(rows, yk)
        fitv = pava(T, yv)
        r2_iso = 1 - ((yv - fitv) ** 2).sum() / ((yv - yv.mean()) ** 2).sum()
        s = R.ols_full(T, yv)
        print("  %-7s isotonic R2 %.4f | linear R2 %.4f | categorical(5) R2 %.4f"
              % (yk, r2_iso, s["r2"], out["models"][yk]["catT(5)"]["r2"]))
        out["iso_%s" % yk] = dict(r2_iso=float(r2_iso), r2_lin=s["r2"],
                                  r2_cat=out["models"][yk]["catT(5)"]["r2"])

    R.save(R.clean(out), "r8c_pairs.json")


if __name__ == "__main__":
    main()

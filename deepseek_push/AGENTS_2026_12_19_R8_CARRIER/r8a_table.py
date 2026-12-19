#!/usr/bin/env python3
"""r8a — build the one table (153 galaxies x both estimators x candidate predictors).

Anchors first: every number the record/R5/R6 quotes must come back before anything else
in R8 is believed.  Then the correlation structure among the candidates.

Information only; adopts nothing; moves no gate word; no git writes.
"""
import numpy as np

import r8lib as R


def main():
    rows = R.build_table(nmin=2, verbose=True)
    n = len(rows)
    out = dict(n=n, predictors={k: v[0] for k, v in R.PREDICTORS.items()}, anchors={}, corr={})

    la_rec = R.arr(rows, "la_rec")
    la_med = R.arr(rows, "la_med")
    la_rot = R.arr(rows, "la_outer_rot")

    # ---------------- anchors ----------------
    A = {}
    for p in ["logSBeff", "T"]:
        for tag, y in [("rec", la_rec), ("med", la_med)]:
            s = R.ols_full(R.arr(rows, p), y)
            A["%s_%s" % (p, tag)] = dict(slope=s["slope"], se=s["se"], r=s["r"], r2=s["r2"],
                                         p=s["p"], n=s["n"])
    # joint fits
    for tag, y in [("rec", la_rec), ("med", la_med)]:
        m = R.ols_multi([R.arr(rows, "logSBeff"), R.arr(rows, "T")], y,
                        names=["logSBeff", "T"])
        A["joint_%s" % tag] = dict(coefs=m["coefs"][1:], ses=m["ses"][1:], r2=m["r2"],
                                   aic=m["aic"], vif=m["vif"], n=m["n"])
    A["corr_T_logSBeff"] = float(np.corrcoef(R.arr(rows, "T"), R.arr(rows, "logSBeff"))[0, 1])
    A["rec_minus_rotmod_outer_max"] = float(np.nanmax(np.abs(la_rec - la_rot)))
    A["corr_rec_med"] = float(np.corrcoef(la_rec, la_med)[0, 1])
    A["sd_la_rec"] = float(la_rec.std(ddof=1))
    A["sd_la_med"] = float(la_med.std(ddof=1))
    A["n_pts_med"] = int(sum(r["n"] for r in rows))
    A["n_pts_all"] = int(sum(r["n_all"] for r in rows))
    # nmin=4 variant (CamB out) for the R5 cross-check
    rows4 = R.build_table(nmin=4)
    s4 = R.ols_full(R.arr(rows4, "logSBeff"), R.arr(rows4, "la_med"))
    A["med_nmin4_logSBeff"] = dict(n=s4["n"], slope=s4["slope"], se=s4["se"], r2=s4["r2"])
    out["anchors"] = A

    print("\n--- anchors ---")
    for k, v in A.items():
        print("%-26s %s" % (k, v if not isinstance(v, dict) else
                            {kk: (round(vv, 4) if isinstance(vv, float) else vv)
                             for kk, vv in v.items()}))

    # ---------------- predictor table / correlations ----------------
    keys = list(R.PREDICTORS)
    C = np.full((len(keys), len(keys)), np.nan)
    for i, a in enumerate(keys):
        xi = R.arr(rows, a)
        for j, b in enumerate(keys):
            xj = R.arr(rows, b)
            m = np.isfinite(xi) & np.isfinite(xj)
            if m.sum() > 10:
                C[i, j] = np.corrcoef(xi[m], xj[m])[0, 1]
    out["corr"] = {"keys": keys, "matrix": C.tolist()}
    out["n_available"] = {k: int(np.isfinite(R.arr(rows, k)).sum()) for k in keys}
    out["sd"] = {k: float(np.nanstd(R.arr(rows, k), ddof=1)) for k in keys}

    print("\n--- |corr| with la_rec / la_med, sorted by la_rec ---")
    order = sorted(keys, key=lambda k: -abs(np.corrcoef(
        np.where(np.isfinite(R.arr(rows, k)), R.arr(rows, k), np.nan)[
            np.isfinite(R.arr(rows, k))],
        la_rec[np.isfinite(R.arr(rows, k))])[0, 1]))
    for k in order:
        x = R.arr(rows, k)
        m = np.isfinite(x)
        r1 = np.corrcoef(x[m], la_rec[m])[0, 1] if m.sum() > 10 else np.nan
        r2 = np.corrcoef(x[m], la_med[m])[0, 1] if m.sum() > 10 else np.nan
        print("%-12s n=%3d  r(rec)=%+.3f  r(med)=%+.3f" % (k, m.sum(), r1, r2))

    # per-galaxy table (for reproducibility / downstream checks)
    keep = ["name", "la_rec", "la_med", "la_outer_rot", "n", "rmed", "router", "sR",
            "T", "Q", "Inc", "D", "SBeff", "SBdisk", "Mb", "Reff", "Rdisk", "Vflat",
            "MHI", "RHI", "L36", "fg", "yN", "x_rec"]
    out["table"] = [{k: (r[k] if not isinstance(r[k], (np.floating, np.integer))
                         else float(r[k])) for k in keep} for r in rows]

    # correlation matrix among the three collinear "axis" variables, printed for the memo
    print("\n--- collinearity of the axis variables (n=153) ---")
    for a in ["T", "logSBeff", "logSBdisk", "logMb", "logReff", "logRdisk", "fg", "logMHI"]:
        line = "%-11s" % a
        for b in ["T", "logSBeff", "logSBdisk", "logMb", "logReff", "logRdisk", "fg", "logMHI"]:
            i, j = keys.index(a), keys.index(b)
            line += " %+0.3f" % C[i, j]
        print(line)

    R.save(R.clean(out), "r8a_table.json")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""R5a — anchor: reproduce every headline number quoted in the R3/R4/record briefs
from a single pipeline, and add the diagnostics R5 needs.

Nothing here is a result; this is the calibration of the instrument.
Information only; no gate word; footings never pooled.
"""
import json

import numpy as np
from scipy import stats

import r5lib as L

OUT = {}


def rep(rows, tag, nmin=4):
    lsb = np.log10(L.arr(rows, "SBeff"))
    rmed = L.arr(rows, "rmed")
    la_med = L.arr(rows, "la_med")
    la_mean = L.arr(rows, "la_mean")
    la_out = L.arr(rows, "la_outer")
    sR = L.arr(rows, "sR")
    d = dict(n=len(rows))
    for k, v in (("la_outer", la_out), ("la_med", la_med), ("la_mean", la_mean)):
        s, se = L.ols(lsb, v)
        d["slope_" + k] = dict(slope=s, se=se)
    s, se = L.ols(lsb, la_med - sR * (rmed - rmed.mean()))
    d["slope_la_med_radial_corrected"] = dict(slope=s, se=se)
    d["sR"] = dict(mean=float(sR.mean()), se=float(sR.std(ddof=1) / np.sqrt(len(sR))),
                   sd=float(sR.std(ddof=1)), median=float(np.median(sR)),
                   frac_pos=float((sR > 0).mean()),
                   sign_p=float(stats.binomtest(int((sR > 0).sum()), len(sR), 0.5).pvalue))
    r, p = stats.pearsonr(rmed, lsb)
    s_rl, se_rl = L.ols(lsb, rmed)
    d["rmed_vs_lsb"] = dict(r=float(r), p=float(p), slope=s_rl, se=se_rl,
                            mean_rmed=float(rmed.mean()), sd_rmed=float(rmed.std(ddof=1)))
    # correlation of sR with the correction weight (this decides whether the corrector
    # is a constant shift or a lever)
    w = rmed - rmed.mean()
    r2, p2 = stats.pearsonr(sR, w)
    d["sR_vs_weight"] = dict(r=float(r2), p=float(p2))
    d["correction"] = dict(mean_term=float(np.mean(sR * w)),
                           sd_term=float(np.std(sR * w, ddof=1)),
                           corr_term_rmed=float(np.corrcoef(sR * w, rmed)[0, 1]))
    OUT[tag] = d
    return d


def main():
    mst, rec, names = L.load_baseline()
    # sample identity check: pinned baseline vs the master-table quality cut used by R3
    alt_names = sorted(k for k, v in mst.items() if v["Q"] != 3 and v["Inc"] >= 30)
    OUT["sample"] = dict(n_pinned=len(names), n_master_qual=len(alt_names),
                         same_set=sorted(names) == alt_names,
                         only_pinned=sorted(set(names) - set(alt_names)),
                         only_master=sorted(set(alt_names) - set(names)))

    rows4 = L.build_sample(nmin=4)
    rows2 = L.build_sample(nmin=2)
    rep(rows4, "nmin4")
    rep(rows2, "nmin2")

    # error-bar structure: where is the estimator's leverage?  eV/Vobs vs radius
    eb = []
    for g in names:
        P = L.read_points(g)
        if P is None:
            continue
        R, Vo, eV, Vg, Vd, Vb = P[:, 0], P[:, 1], P[:, 2], P[:, 3], P[:, 4], P[:, 5]
        gbar = L.gbars(R, Vg, Vd, Vb)
        y = gbar / L.A0
        eb.append(np.column_stack([R, eV / Vo, y, gbar / L.gobss(R, Vo)]))
    E = np.vstack(eb)
    q = np.quantile(E[:, 0], [0, .25, .5, .75, .9, 1.0])
    bins = np.digitize(E[:, 0], q[1:-1])
    OUT["error_structure"] = dict(
        n_pts=int(len(E)),
        med_frac_err=float(np.median(E[:, 1])),
        by_radius_bin=[dict(r_lo=float(q[i]), r_hi=float(q[i + 1]),
                            n=int((bins == i).sum()),
                            med_frac_err=float(np.median(E[bins == i, 1])),
                            med_y=float(np.median(E[bins == i, 2])),
                            med_D=float(np.median(E[bins == i, 3])))
                       for i in range(len(q) - 1)])
    json.dump(OUT, open("r5a_anchor.json", "w"), indent=1)

    for tag in ("nmin4", "nmin2"):
        d = OUT[tag]
        print(f"[{tag}] n={d['n']}")
        for k in ("slope_la_outer", "slope_la_med", "slope_la_mean",
                  "slope_la_med_radial_corrected"):
            print(f"   {k:34s} {d[k]['slope']:+.4f} +- {d[k]['se']:.4f}")
        print("   sR mean %+.4f +- %.4f sd %.3f frac+ %.3f sign_p %.4f"
              % (d["sR"]["mean"], d["sR"]["se"], d["sR"]["sd"],
                 d["sR"]["frac_pos"], d["sR"]["sign_p"]))
        print("   rmed vs lsb r=%+.3f p=%.2e slope %.3f+-%.3f"
              % (d["rmed_vs_lsb"]["r"], d["rmed_vs_lsb"]["p"],
                 d["rmed_vs_lsb"]["slope"], d["rmed_vs_lsb"]["se"]))
        print("   sR vs (rmed-rbar) r=%+.3f p=%.2e" % (d["sR_vs_weight"]["r"], d["sR_vs_weight"]["p"]))
    print("sample:", OUT["sample"])
    print("error structure: med frac err %.3f" % OUT["error_structure"]["med_frac_err"])
    for b in OUT["error_structure"]["by_radius_bin"]:
        print("  R %.2f-%.2f n %4d  eV/V %.3f  y %.2f  D %.2f"
              % (b["r_lo"], b["r_hi"], b["n"], b["med_frac_err"], b["med_y"], b["med_D"]))


if __name__ == "__main__":
    main()

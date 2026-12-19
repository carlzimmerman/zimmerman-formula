#!/usr/bin/env python3
"""r8h — the handful of derived numbers the memo quotes, all traceable to one place.

  (1) effect amplitudes (dex over the observed range, and per 1 sd of the predictor);
  (2) the constancy of b_T / b_SBeff across the stellar-normalisation sweep (one-axis test);
  (3) the variance budget: observed / noise / intrinsic, and each model's R2 as a fraction
      of the attainable R2;
  (4) the tail decomposition (how much of each slope lives in T >= 10);
  (5) the fiducial joint fits.
"""
import json
import os

import numpy as np

import r8lib as R

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    rows = R.build_table(nmin=2)
    out = {}
    T = R.arr(rows, "T")
    SB = R.arr(rows, "logSBeff")

    # (1) amplitudes
    print("=== (1) effect amplitudes ===")
    amp = {}
    for yk in ["la_rec", "la_med"]:
        y = R.arr(rows, yk)
        amp[yk] = {}
        for k in ["logSBeff", "T", "logSBdisk", "logMb"]:
            x = R.arr(rows, k)
            s = R.ols_full(x, y)
            amp[yk][k] = dict(b=s["slope"], se=s["se"],
                              dex_full=float(s["slope"] * (np.nanmax(x) - np.nanmin(x))),
                              dex_per_sd=float(s["slope"] * np.nanstd(x, ddof=1)),
                              range=[float(np.nanmin(x)), float(np.nanmax(x))])
            print("  %-7s %-10s b %+0.4f  full-range %+0.3f dex  per sd %+0.3f dex"
                  % (yk, k, s["slope"], amp[yk][k]["dex_full"], amp[yk][k]["dex_per_sd"]))
    out["amplitude"] = amp

    # (2) ratio constancy across the stellar sweep
    print("\n=== (2) b_T / b_SBeff across the stellar sweep (one-axis test) ===")
    ud = json.load(open(os.path.join(HERE, "r8e_ud.json")))["scans"]["common_scale"]
    dSBdT = float(np.polyfit(T, SB, 1)[0])
    rat = {}
    for yk in ["la_rec", "la_med"]:
        r = []
        for f in ud:
            bsb = f["fit"][yk]["logSBeff"][0]
            bt = f["fit"][yk]["T"][0]
            r.append((f["s"], bt / bsb if bsb else np.nan))
        r = np.array([x for x in r if x[0] <= 1.4])     # where the slope is still alive
        print("  %-7s ratio mean %+0.3f  sd %+0.3f  (s<=1.4) | dSBeff/dT = %+0.3f"
              % (yk, np.nanmean(r[:, 1]), np.nanstd(r[:, 1], ddof=1), dSBdT))
        rat[yk] = dict(mean=float(np.nanmean(r[:, 1])), sd=float(np.nanstd(r[:, 1], ddof=1)),
                       list=[[float(a), float(b)] for a, b in r])
    out["ratio"] = dict(dSBdT=dSBdT, by_est=rat)

    # (3) variance budget
    print("\n=== (3) variance budget ===")
    nz = json.load(open(os.path.join(HERE, "r8f_noise.json")))
    best = json.load(open(os.path.join(HERE, "r8c_pairs.json")))["models"]
    bud = {}
    for yk in ["la_rec", "la_med"]:
        lam = nz[yk]["lam"]
        bm = max(best[yk].items(), key=lambda kv: -(kv[1]["aic"]))
        entry = dict(sd_obs=nz[yk]["sd_obs"], sd_noise=nz[yk]["noise_sd_rms"],
                     sd_int=nz[yk]["sd_intrinsic"], lam=lam,
                     r2_single_sbeff=nz[yk]["logSBeff"]["r2"],
                     r2_best_model=bm[1]["r2"], best_model_name=bm[0],
                     frac_explained_by_sbeff=nz[yk]["logSBeff"]["r2"] / lam,
                     frac_explained_by_best=bm[1]["r2"] / lam)
        bud[yk] = entry
        print("  %-7s sd_obs %.3f | noise %.3f | intrinsic %.3f | lambda %.3f"
              % (yk, entry["sd_obs"], entry["sd_noise"], entry["sd_int"], lam))
        print("          best model %-14s R2 %.3f = %.0f%% of the attainable %.3f"
              % (bm[0], bm[1]["r2"], 100 * entry["frac_explained_by_best"], lam))
    out["budget"] = bud

    # (4) tail decomposition
    print("\n=== (4) tail decomposition ===")
    subsets = {"all": np.ones(len(T), bool), "T<=9": T <= 9, "T>=10": T >= 10,
               "T<=7": T <= 7, "T>=8": T >= 8, "T==10": T == 10}
    tail = {}
    for yk in ["la_rec", "la_med"]:
        y = R.arr(rows, yk)
        tail[yk] = {}
        for name, m in subsets.items():
            a = R.ols_full(SB[m], y[m])
            b = R.ols_full(T[m], y[m]) if np.ptp(T[m]) > 0 else dict(slope=np.nan, se=np.nan)
            tail[yk][name] = dict(n=int(m.sum()), sb=[a["slope"], a["se"]],
                                  t=[b["slope"], b["se"]])
            ts = ("%+0.4f+-%0.4f" % (b["slope"], b["se"])
                  if np.isfinite(b["slope"]) else "n/a (single type)")
            print("  %-7s %-5s n=%3d SBeff %+0.4f+-%0.4f | T %s"
                  % (yk, name, m.sum(), a["slope"], a["se"], ts))
        drop = tail[yk]["T<=9"]["sb"][0]
        full = tail[yk]["all"]["sb"][0]
        tail[yk]["fraction_of_slope_in_T>=10"] = float((full - drop) / full)
        print("          fraction of the SBeff slope carried by T>=10: %.0f%%"
              % (100 * (full - drop) / full))
    out["tail"] = tail

    # (5) fiducial joint fits
    print("\n=== (5) fiducial joint fits ===")
    joint = {}
    for yk in ["la_rec", "la_med"]:
        y = R.arr(rows, yk)
        d = {}
        for name, cols in [("SBeff+Mb", ["logSBeff", "logMb"]),
                           ("SBeff+T", ["logSBeff", "T"]),
                           ("SBeff+Q", ["logSBeff", "Q"]),
                           ("SBeff+Mb+Q", ["logSBeff", "logMb", "Q"]),
                           ("T+Mb", ["T", "logMb"])]:
            m = R.ols_multi([R.arr(rows, c) for c in cols], y, names=cols)
            d[name] = dict(names=cols, coefs=m["coefs"][1:], ses=m["ses"][1:],
                           r2=m["r2"], aic=m["aic"], vif=m["vif"])
            print("  %-7s %-11s %s  r2 %.3f" % (yk, name,
                  " ".join("%s %+0.4f+-%0.4f" % (c, b, s) for c, b, s in
                           zip(cols, m["coefs"][1:], m["ses"][1:])), m["r2"]))
        joint[yk] = d
    out["joint"] = joint

    R.save(R.clean(out), "r8_summary.json")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""R7 step 4 — whose bias is it?  A 3x3 (estimator, truth-law) matrix, the same
matrix on the real data, and a footing scan.

Three single-point inversions, each exact for one law:
  formB    a0_eff = gobs(gobs-gbar)/gbar   <- the record's estimator (used by R3-R6)
  a0line   a0_eff = (gobs^2-gbar^2)/gbar   <- exact for the framework's a0-line
  simplemu a0_eff = gobs-gbar              <- exact for mu = x/(1+x)
Under a constant-a0 law the off-diagonal cells measure how much slope the
estimator manufactures out of nothing.  The diagonal cells are the pure
noise+selection nulls.

Writes r7_estimator.json.  Information only; no gate word.
"""
import json
import os

import numpy as np

from r7_common import A0, ALT, HERE, collect, gbar_gobs, load_rows, rotmod

ESTS = ("formB", "a0line", "simplemu")
LAWS = ("a0line", "simplemu", "formB")
NSIM = 100
KEYS = ("unweighted_mean", "unweighted_se", "pooled_fe", "median", "neg_frac",
        "sd_slopes", "n_gal", "n_pts", "Q", "random_effects_mean", "random_effects_se")


def summ(runs, keys=KEYS):
    return {k: dict(mean=float(np.mean([r[k] for r in runs])),
                    sd=float(np.std([r[k] for r in runs], ddof=1)))
            for k in keys if k in runs[0]}


def main():
    rows = load_rows()
    out = {"a0_canonical": A0, "a0_alt": ALT}

    # ---- A. real data under each estimator -------------------------------
    out["real"] = {}
    for est in ESTS:
        z = collect(rows, "real", est=est)
        out["real"][est] = {k: z[k] for k in KEYS}

    # ---- B. 3x3 null matrix ----------------------------------------------
    out["null_matrix"] = {}
    for est in ESTS:
        out["null_matrix"][est] = {}
        for law in LAWS:
            z0 = collect(rows, law, noise=False, est=est)          # deterministic
            runs = [collect(rows, law, seed=int(7 * i + 13), noise=True, est=est)
                    for i in range(NSIM)]
            d = summ(runs)
            d["noiseless"] = {k: z0[k] for k in KEYS}
            out["null_matrix"][est][law] = d

    # ---- C. footing scan (a0-line truth, the record estimator) -----------
    out["footing_scan"] = {}
    for lab, a0 in (("canonical", A0), ("alt", ALT), ("1.5x", 1.5 * A0), ("1.8x", 1.8 * A0)):
        out["footing_scan"][lab] = {"a0": a0}
        z0 = collect(rows, "a0line", noise=False, est="formB", a0=a0)
        out["footing_scan"][lab]["noiseless"] = {k: z0[k] for k in KEYS}
        for k in (1.0, 2.0):
            runs = [collect(rows, "a0line", seed=int(11 * i + 5), noise=True,
                            est="formB", a0=a0, nscale=k) for i in range(NSIM)]
            out["footing_scan"][lab][f"nscale{k}"] = summ(runs)

    # observed median a0_eff level, for the level-matching column
    lev = []
    for r in rows:
        P = rotmod(r["name"])
        gbar, gobs = gbar_gobs(P)
        a = (gbar / A0) * (gobs / gbar) * (gobs / gbar - 1.0)
        m = (a > 0) & ((P[:, 6] + P[:, 7]) > 0)
        if m.sum() >= 4:
            lev.append(np.log10(a[m]))
    out["real_median_log10_a0eff_over_a0"] = float(np.median(np.concatenate(lev)))

    json.dump(out, open(os.path.join(HERE, "r7_estimator.json"), "w"), indent=1, default=float)

    print("REAL DATA, three estimators (151 galaxies)")
    print(f"{'est':9s} {'unw':>8s} {'+-':>7s} {'median':>8s} {'FE':>8s} {'neg%':>6s} {'SD':>6s} {'Q':>7s}")
    for est in ESTS:
        d = out["real"][est]
        print(f"{est:9s} {d['unweighted_mean']:+.4f} {d['unweighted_se']:7.4f} "
              f"{d['median']:+.4f} {d['pooled_fe']:+.4f} {d['neg_frac']*100:6.1f} "
              f"{d['sd_slopes']:6.3f} {d['Q']:7.0f}  n={d['n_gal']}/{d['n_pts']}")
    print("\nNULL MATRIX  (rows estimator, cols truth; noiseless | eV noise) unw mean / FE")
    hdr = "          " + "".join(f"{l:>26s}" for l in LAWS)
    print(hdr)
    for est in ESTS:
        line = f"{est:9s} "
        for law in LAWS:
            d = out["null_matrix"][est][law]
            line += f"{d['noiseless']['unweighted_mean']:+.3f}/{d['unweighted_mean']['mean']:+.3f}" \
                    f" {d['noiseless']['pooled_fe']:+.3f}/{d['pooled_fe']['mean']:+.3f}   "
        print(line)
    print("\nFOOTING SCAN (a0-line truth, formB estimator)")
    for lab, d in out["footing_scan"].items():
        s1, s2 = d["nscale1.0"], d["nscale2.0"]
        print(f"  {lab:10s} a0 {d['a0']:.4e}  noiseless unw {d['noiseless']['unweighted_mean']:+.4f}"
              f" FE {d['noiseless']['pooled_fe']:+.4f}"
              f" | k1 {s1['unweighted_mean']['mean']:+.4f} SD {s1['sd_slopes']['mean']:.3f}"
              f" | k2 {s2['unweighted_mean']['mean']:+.4f} SD {s2['sd_slopes']['mean']:.3f}"
              f" npts {s2['n_pts']['mean']:.0f}")
    print("  observed median log10(a0_eff/a0):", round(out["real_median_log10_a0eff_over_a0"], 3))


if __name__ == "__main__":
    main()

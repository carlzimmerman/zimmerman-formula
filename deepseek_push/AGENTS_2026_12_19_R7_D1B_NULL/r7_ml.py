#!/usr/bin/env python3
"""R7 step 7 — does the stellar M/L assumption let the null manufacture the slope?

REDTEAM showed the *SBeff* slope of a0_eff is a strong function of Upsilon_d
(d/law 0.218 at 0.3 -> 0.000 at 0.853).  The within-galaxy SB slope could in
principle ride the same lever: a higher disk M/L makes gbar track SB more
closely (larger dlog gbar/dlog SB), which amplifies whatever algebraic bias the
estimator has.  Scan (Ud, Ub) for the real data and for the a0-line null with
the record's estimator.

Writes r7_ml.json.  Information only; no gate word.
"""
import json
import os

import numpy as np

from r7_common import HERE, collect, load_rows

NSIM = 120
GRID = ((0.3, 0.5), (0.5, 0.7), (0.7, 0.7), (0.9, 0.7), (0.5, 1.0))


def main():
    rows = load_rows()
    out = {}
    for ud, ub in GRID:
        lab = f"Ud{ud}_Ub{ub}"
        real = collect(rows, "real", ud=ud, ub=ub)
        n0 = collect(rows, "a0line", noise=False, ud=ud, ub=ub)
        runs = [collect(rows, "a0line", seed=int(17 * i + 3), noise=True,
                        ud=ud, ub=ub, nscale=2.0) for i in range(NSIM)]
        out[lab] = dict(
            ud=ud, ub=ub,
            real=dict(unweighted_mean=real["unweighted_mean"],
                      unweighted_se=real["unweighted_se"],
                      pooled_fe=real["pooled_fe"], median=real["median"],
                      sd_slopes=real["sd_slopes"], n_gal=real["n_gal"], n_pts=real["n_pts"]),
            null_noiseless=dict(unweighted_mean=n0["unweighted_mean"],
                                pooled_fe=n0["pooled_fe"], median=n0["median"]),
            null_k2=dict(unweighted_mean=float(np.mean([r["unweighted_mean"] for r in runs])),
                         unweighted_sd=float(np.std([r["unweighted_mean"] for r in runs], ddof=1)),
                         pooled_fe=float(np.mean([r["pooled_fe"] for r in runs])),
                         sd_slopes=float(np.mean([r["sd_slopes"] for r in runs]))))
    json.dump(out, open(os.path.join(HERE, "r7_ml.json"), "w"), indent=1, default=float)
    print(f"{'Ud':>4s} {'Ub':>4s} | {'real unw':>9s} {'real FE':>8s} {'real SD':>8s} "
          f"| {'null0 unw':>9s} {'null2 unw':>9s} {'null2 FE':>8s}")
    for lab, d in out.items():
        print(f"{d['ud']:4.1f} {d['ub']:4.1f} | {d['real']['unweighted_mean']:+9.4f} "
              f"{d['real']['pooled_fe']:+8.4f} {d['real']['sd_slopes']:8.3f} "
              f"| {d['null_noiseless']['unweighted_mean']:+9.4f} "
              f"{d['null_k2']['unweighted_mean']:+9.4f} {d['null_k2']['pooled_fe']:+8.4f}")


if __name__ == "__main__":
    main()

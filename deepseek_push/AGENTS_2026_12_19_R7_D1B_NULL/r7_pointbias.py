#!/usr/bin/env python3
"""R7 step 10 — single-point Monte Carlo of the a0_eff > 0 cut.

Why the constant-a0 null drifts POSITIVE with noise: in the Newtonian limit
y - 1 = a0/(2 gbar), so the estimator differences two nearly equal
accelerations and its fractional error scales with gbar/a0; the one-sided
positivity cut then keeps only the upward half.  Quantify it at fixed sigma_V/V.

Writes r7_pointbias.json.  Information only; no gate word.
"""
import json
import os

import numpy as np

from r7_common import A0, HERE, KPC

US = (0.01, 0.05, 0.1, 0.3, 1.0, 3.0, 5.0, 20.0, 100.0)
SDRAWS = 400_000
S = 0.10
R = 3.0


def main():
    rng = np.random.default_rng(0)
    out = {"s_frac": S, "n_draws": SDRAWS, "R_kpc": R, "rows": {}}
    for u in US:
        gbar = u * A0
        gt = np.sqrt(gbar ** 2 + A0 * gbar)
        Vt = np.sqrt(gt * R * KPC / 1e6)
        V = Vt * (1.0 + rng.normal(0.0, S, SDRAWS))
        gobs = V ** 2 * 1e6 / (R * KPC)
        a = (gbar / A0) * (gobs / gbar) * (gobs / gbar - 1.0)
        keep = a > 0
        exact = np.sqrt(1 + 1 / u) / (1 + np.sqrt(1 + 1 / u))
        out["rows"][str(u)] = dict(
            noiseless=float(exact),
            mean_surviving=float(a[keep].mean()),
            median_surviving=float(np.median(a[keep])),
            frac_surviving=float(keep.mean()),
            mean_all=float(a.mean()),
        )
    json.dump(out, open(os.path.join(HERE, "r7_pointbias.json"), "w"), indent=1, default=float)
    print(f"{'gbar/a0':>8s} {'noiseless':>10s} {'mean(keep)':>11s} {'median(keep)':>13s} {'frac':>7s}")
    for u in US:
        d = out["rows"][str(u)]
        print(f"{u:8.2f} {d['noiseless']:10.3f} {d['mean_surviving']:11.3f} "
              f"{d['median_surviving']:13.3f} {d['frac_surviving']:7.3f}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""R7 step 9 — is there ANY constant-a0 law that fits both D1b numbers?

The a0-line and simple-mu bracket the two D1b statistics in opposite ways
(a0-line: FE right, unweighted mean wrong; simple-mu: unweighted mean right,
FE wrong by 20x).  If a one-parameter family joining them had a member that
fitted both, "constant a0" would still be viable.  Interpolate the interpolation
function itself,

    mu_lambda(x) = (1-lam) * sqrt(x/(1+x)) + lam * x/(1+x),     x = gbar/a0
    gobs = gbar / mu_lambda

which is exactly the a0-line at lam 0 (mu = sqrt(x/(1+x)) <=> gobs^2-gbar^2 = a0 gbar)
and exactly simple-mu at lam 1, and is a legitimate mu at every lam in between.

Writes r7_family.json.  Information only; no gate word.
"""
import json
import os

import numpy as np

from r7_common import A0, HERE, KPC, gal_slope, gbar_gobs, load_rows, rotmod, zoo

LAMS = (0.0, 0.2, 0.4, 0.6, 0.8, 1.0)
NSIM = 120


def collect_family(rows, lam, seed, nscale=1.0):
    rng = np.random.default_rng(seed)
    S, N, V, SE = [], [], [], []
    for r in rows:
        P = rotmod(r["name"])
        R, Vo, eV = P[:, 0], P[:, 1], P[:, 2]
        gbar, _ = gbar_gobs(P)
        x = gbar / A0
        mu = (1 - lam) * np.sqrt(x / (1 + x)) + lam * x / (1 + x)
        gt = gbar / mu
        Vt = np.sqrt(gt * R * KPC / 1e6)
        Vobs = Vt + rng.normal(0.0, 1.0, len(Vt)) * eV * nscale
        gobs = Vobs ** 2 * 1e6 / (R * KPC)
        a = (gbar / A0) * (gobs / gbar) * (gobs / gbar - 1.0)
        res = gal_slope(P[:, 6] + P[:, 7], a)
        if res is None:
            continue
        S.append(res["slope"]); N.append(res["n"]); V.append(res["var"]); SE.append(res["se"])
    z = zoo(np.array(S), np.array(N), np.array(V), np.array(SE))
    z["lam"] = lam
    return z


def main():
    rows = load_rows()
    out = {"lams": list(LAMS), "nsim": NSIM, "scan": {}}
    for lam in LAMS:
        n0 = collect_family(rows, lam, seed=0, nscale=0.0)
        runs = [collect_family(rows, lam, seed=int(7 * i + 19)) for i in range(NSIM)]
        keys = ("unweighted_mean", "pooled_fe", "median", "sd_slopes", "neg_frac", "n_pts")
        out["scan"][str(lam)] = dump = {
            "noiseless": {k: n0[k] for k in keys},
            **{k: dict(mean=float(np.mean([r[k] for r in runs])),
                       sd=float(np.std([r[k] for r in runs], ddof=1))) for k in keys},
        }
    json.dump(out, open(os.path.join(HERE, "r7_family.json"), "w"), indent=1, default=float)
    print(f"{'lam':>5s} {'unw(eV)':>9s} {'FE(eV)':>9s} {'median':>8s} {'SD':>6s} {'neg%':>6s}"
          f" | {'unw(0)':>8s} {'FE(0)':>8s}")
    for lam in LAMS:
        d = out["scan"][str(lam)]
        print(f"{lam:5.1f} {d['unweighted_mean']['mean']:+9.4f} {d['pooled_fe']['mean']:+9.4f} "
              f"{d['median']['mean']:+8.4f} {d['sd_slopes']['mean']:6.3f} "
              f"{d['neg_frac']['mean']*100:6.1f} | {d['noiseless']['unweighted_mean']:+8.4f} "
              f"{d['noiseless']['pooled_fe']:+8.4f}")
    print("OBSERVED  -0.1011    -0.0082  -0.0611  0.368   58.3 |")


if __name__ == "__main__":
    main()

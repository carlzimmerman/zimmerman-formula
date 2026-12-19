#!/usr/bin/env python3
"""R7 step 6 — decouple "the null under-predicts the SCATTER" from
"the null under-predicts the MEAN".

The eV-only null gives SD(per-galaxy slope) 0.18 against the observed 0.368, so
the null's error model is missing the real mass-model / non-circular / M/L
scatter.  Inflating the Vobs noise to match the SD pushes the mean the WRONG way
(r7_scan), because the positivity cut is asymmetric in V.  Here the extra
scatter is injected where the real scatter actually lives — multiplicatively in
a0_eff, symmetric in log — which leaves the mean untouched by construction.
If the observed mean could be bought with scatter alone, this null would show it.

Writes r7_scatter.json.  Information only; no gate word.
"""
import json
import os

import numpy as np

from r7_common import (A0, HERE, SBSIG_MIN, NMIN, gal_slope, gbar_gobs,
                       law_gobs, load_rows, ols, rotmod)

SIGMAS = (0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40)
NSIM = 200


def one(sig, seed):
    rng = np.random.default_rng(seed)
    S, N, V, SE = [], [], [], []
    for r in load_rows():
        P = rotmod(r["name"])
        gbar, _ = gbar_gobs(P)
        # a0_eff that the estimator returns on the TRUE a0-line, then log-symmetric
        # measurement scatter injected where the real scatter lives
        gt = law_gobs(gbar, "a0line")
        y = gt / gbar
        a = (gbar / A0) * y * (y - 1.0)
        SB = P[:, 6] + P[:, 7]
        m0 = (a > 0) & (SB > 0)
        if m0.sum() < NMIN:
            continue
        a = a * 10 ** rng.normal(0.0, sig, len(a))
        res = gal_slope(SB, a)
        if res is None:
            continue
        S.append(res["slope"]); N.append(res["n"]); V.append(res["var"]); SE.append(res["se"])
    S, N, V, SE = map(np.array, (S, N, V, SE))
    w = 1 / SE ** 2
    return dict(unweighted_mean=float(S.mean()),
                unweighted_se=float(S.std(ddof=1) / np.sqrt(len(S))),
                sd_slopes=float(S.std(ddof=1)),
                pooled_fe=float((V * N * S).sum() / (V * N).sum()),
                median=float(np.median(S)),
                neg_frac=float((S < 0).mean()), n_gal=len(S))


def main():
    out = {"sigmas": list(SIGMAS), "nsim": NSIM, "scan": {}}
    for s in SIGMAS:
        runs = [one(s, seed=int(100 * s) + i) for i in range(NSIM)]
        out["scan"][str(s)] = {k: dict(mean=float(np.mean([r[k] for r in runs])),
                                      sd=float(np.std([r[k] for r in runs], ddof=1)))
                               for k in runs[0]}
    json.dump(out, open(os.path.join(HERE, "r7_scatter.json"), "w"), indent=1, default=float)
    print(f"{'sigma':>6s} {'unw':>8s} {'sd':>7s} {'SDslopes':>9s} {'FE':>8s} {'median':>8s} {'neg%':>6s}")
    for s in SIGMAS:
        d = out["scan"][str(s)]
        print(f"{s:6.2f} {d['unweighted_mean']['mean']:+.4f} {d['unweighted_mean']['sd']:7.4f} "
              f"{d['sd_slopes']['mean']:9.3f} {d['pooled_fe']['mean']:+.4f} "
              f"{d['median']['mean']:+.4f} {d['neg_frac']['mean']*100:6.1f}")
    print("observed                  -0.1011  0.0299     0.368  -0.0082  -0.0611   58.3")


if __name__ == "__main__":
    main()

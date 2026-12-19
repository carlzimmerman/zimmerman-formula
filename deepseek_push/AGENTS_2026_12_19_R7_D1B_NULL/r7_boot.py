#!/usr/bin/env python3
"""R7 step 8 — galaxy bootstrap on the two headline numbers, so the z-scores in
the memo against the null distributions are computed against a real SE for the
pooled fixed-effect slope (which has none in closed form here).

Writes r7_boot.json.  Information only; no gate word.
"""
import json
import os

import numpy as np

from r7_common import HERE, gal_slope, gbar_gobs, load_rows, rotmod, zoo

NBOOT = 4000


def main():
    S, N, V, SE = [], [], [], []
    for r in load_rows():
        P = rotmod(r["name"])
        gbar, gobs = gbar_gobs(P)
        a = (gbar / 9.360324825027975e-11) * (gobs / gbar) * (gobs / gbar - 1.0)
        res = gal_slope(P[:, 6] + P[:, 7], a)
        if res is None:
            continue
        S.append(res["slope"]); N.append(res["n"]); V.append(res["var"]); SE.append(res["se"])
    S, N, V, SE = map(np.array, (S, N, V, SE))
    out = {"n_gal": int(len(S)), "n_boot": NBOOT, "point": zoo(S, N, V, SE)}
    rng = np.random.default_rng(3)
    gu, gf, gm = [], [], []
    for _ in range(NBOOT):
        j = rng.integers(0, len(S), len(S))
        gu.append(S[j].mean())
        gf.append((V[j] * N[j] * S[j]).sum() / (V[j] * N[j]).sum())
        gm.append(np.median(S[j]))
    out["bootstrap"] = {
        "unweighted_mean": dict(mean=float(np.mean(gu)), se=float(np.std(gu, ddof=1))),
        "pooled_fe": dict(mean=float(np.mean(gf)), se=float(np.std(gf, ddof=1))),
        "median": dict(mean=float(np.mean(gm)), se=float(np.std(gm, ddof=1))),
    }
    json.dump(out, open(os.path.join(HERE, "r7_boot.json"), "w"), indent=1, default=float)
    print(json.dumps(out["bootstrap"], indent=1))
    print("point:", round(out["point"]["unweighted_mean"], 4),
          round(out["point"]["pooled_fe"], 4), round(out["point"]["median"], 4))


if __name__ == "__main__":
    main()

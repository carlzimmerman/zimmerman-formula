#!/usr/bin/env python3
"""R7 step 3 — scatter-matched null scan.

The eV-only null gives SD(per-galaxy slope) 0.18 against the observed 0.368, so
its error model is incomplete (nothing in it carries the real mass-model /
non-circular / inclination scatter).  Inflate the Vobs noise by k and ask:
at the k that reproduces the observed SD (and, independently, the observed
number of surviving points), does the null also reproduce the observed
unweighted mean -0.101?  If it does, D1b is a statistical artefact; if the
mean stays near zero while the scatter matches, it is not.

Writes r7_scan.json.  Information only; no gate word.
"""
import json
import os

import numpy as np

from r7_common import (A0, HERE, KPC, collect, gbar_gobs, load_rows, rotmod)

KS = (1.0, 1.5, 2.0, 2.5, 3.0, 4.0)
NSIM = 150


def collect_k(rows, law, k, nsim, seed0):
    """Same pipeline as r7_common.collect, with Vobs noise scaled by k."""
    rng = np.random.default_rng(seed0)
    out = []
    for _ in range(nsim):
        import r7_common as rc
        S, N, VAR, SE = [], [], [], []
        ncut_pos = 0
        npts_all = 0
        for r in rows:
            g = r["name"]
            P = rotmod(g)
            R, Vo, eV, Vg, Vd, Vb, SBd, SBb = P.T
            gbar, _ = gbar_gobs(P)
            if law == "a0line":
                gt = np.sqrt(gbar ** 2 + A0 * gbar)
            else:
                gt = gbar + A0
            Vt = np.sqrt(gt * R * KPC / 1e6)
            Vobs = Vt + rng.normal(0.0, 1.0, len(Vt)) * eV * k
            gobs = Vobs ** 2 * 1e6 / (R * KPC)
            a = (gbar / A0) * (gobs / gbar) * (gobs / gbar - 1.0)
            SB = SBd + SBb
            npts_all += len(P)
            ncut_pos += int(((a <= 0) & (SB > 0)).sum())
            res = rc.gal_slope(SB, a)
            if res is None:
                continue
            S.append(res["slope"]); N.append(res["n"])
            VAR.append(res["var"]); SE.append(res["se"])
        z = rc.zoo(np.array(S), np.array(N), np.array(VAR), np.array(SE))
        z["frac_a0_neg"] = ncut_pos / max(npts_all, 1)
        out.append(z)
    return out


def summ(runs, keys=("unweighted_mean", "pooled_fe", "median", "sd_slopes", "Q",
                     "neg_frac", "n_gal", "n_pts", "frac_a0_neg", "median_se_per_gal",
                     "random_effects_mean", "random_effects_se", "tau2")):
    o = {}
    for k in keys:
        v = np.array([r[k] for r in runs], float)
        o[k] = dict(mean=float(v.mean()), sd=float(v.std(ddof=1)),
                    p16=float(np.percentile(v, 16)), p84=float(np.percentile(v, 84)))
    return o


def main():
    rows = load_rows()
    out = {"ks": list(KS), "nsim": NSIM, "scan": {}}
    real = collect(rows, "real")
    out["real"] = {k: real[k] for k in ("unweighted_mean", "pooled_fe", "median",
                                        "sd_slopes", "Q", "neg_frac", "n_gal", "n_pts")}
    for law in ("a0line", "simplemu"):
        out["scan"][law] = {}
        for k in KS:
            runs = collect_k(rows, law, k, NSIM,
                             seed0=int(1000 * k) + (0 if law == "a0line" else 31))
            out["scan"][law][str(k)] = summ(runs)
    json.dump(out, open(os.path.join(HERE, "r7_scan.json"), "w"), indent=1, default=float)

    print(f"{'law':9s} {'k':>4s} {'unw':>8s} {'+-':>7s} {'median':>8s} {'FE':>8s} "
          f"{'SD':>6s} {'Q':>7s} {'neg%':>6s} {'npts':>6s} {'a0neg%':>7s}")
    print(f"{'REAL':9s} {'':>4s} {real['unweighted_mean']:+.4f} {real['unweighted_se']:7.4f} "
          f"{real['median']:+.4f} {real['pooled_fe']:+.4f} {real['sd_slopes']:6.3f} "
          f"{real['Q']:7.0f} {real['neg_frac']*100:6.1f} {real['n_pts']:6d} {'0.067':>7s}")
    for law in ("a0line", "simplemu"):
        for k in KS:
            d = out["scan"][law][str(k)]
            print(f"{law:9s} {k:4.1f} {d['unweighted_mean']['mean']:+.4f} "
                  f"{d['unweighted_mean']['sd']:7.4f} {d['median']['mean']:+.4f} "
                  f"{d['pooled_fe']['mean']:+.4f} {d['sd_slopes']['mean']:6.3f} "
                  f"{d['Q']['mean']:7.0f} {d['neg_frac']['mean']*100:6.1f} "
                  f"{d['n_pts']['mean']:6.0f} {d['frac_a0_neg']['mean']*100:7.2f}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""R7 step 2 — the D1b null: is the within-galaxy SB slope (-0.10 unweighted)
manufactured by the estimator / cuts / selection when a0 is constant?

Monte-Carlo: keep the real (R, Vgas, Vdisk, Vbul, SBdisk, SBbul) and the real
per-point eV; synthesise Vobs from a constant-a0 law
    a0line   : gobs^2 - gbar^2 = a0 gbar      (== standard nu, gbar*sqrt(1+a0/gbar))
    simplemu : gobs = gbar + a0               (mu = x/(1+x), the "form-B" law)
add the quoted noise, then run the identical estimator, cuts and weighting zoo.

Also: observed Vobs kept, a0_eff vs a shuffled / reversed / transplanted SB profile.

Writes r7_null.json.  Information only; no gate word.
"""
import json
import os

import numpy as np
from scipy import stats

from r7_common import (A0, HERE, NMIN, SBSIG_MIN, collect, gbar_gobs, load_rows,
                       rotmod, zoo)

NSIM = 500
KEYS = ("unweighted_mean", "unweighted_se", "median", "pooled_fe", "n_weighted",
        "ivw_mean", "random_effects_mean", "random_effects_se", "Q", "sd_slopes",
        "neg_frac", "median_se_per_gal", "n_gal", "n_pts", "tau2")


def summarise(runs, keys=KEYS):
    o = {}
    for k in keys:
        v = np.array([r[k] for r in runs if k in r], dtype=float)
        if not len(v):
            continue
        o[k] = dict(mean=float(v.mean()), sd=float(v.std(ddof=1)),
                    median=float(np.median(v)),
                    p05=float(np.percentile(v, 5)), p95=float(np.percentile(v, 95)),
                    p16=float(np.percentile(v, 16)), p84=float(np.percentile(v, 84)),
                    min=float(v.min()), max=float(v.max()))
    return o


def mc(law, nsim=NSIM, noise=True, base=0, **kw):
    runs = [collect(load_rows(), law, seed=base + i, noise=noise, **kw)
            for i in range(nsim)]
    return runs


def main():
    rows = load_rows()
    out = {}

    # ---------------- real-data reference ----------------------------------
    real = collect(rows, "real")
    out["real"] = {k: real[k] for k in KEYS}

    # ---------------- 1. null Monte Carlo ----------------------------------
    configs = {
        "a0line_noise": dict(law="a0line", noise=True),
        "a0line_noiseless": dict(law="a0line", noise=False),
        "simplemu_noise": dict(law="simplemu", noise=True),
        "simplemu_noiseless": dict(law="simplemu", noise=False),
    }
    out["null"] = {}
    per_gal_null = {}
    for lab, cfg in configs.items():
        nsim = NSIM if cfg["noise"] else 1
        runs = [collect(rows, cfg["law"], seed=base_i, noise=cfg["noise"],
                        return_per_gal=cfg["noise"]) for base_i in range(nsim)]
        out["null"][lab] = summarise(runs)
        if cfg["noise"]:
            acc = {}
            for r in runs:
                for p in r["per_gal"]:
                    acc.setdefault(p["name"], []).append(p["slope"])
            names = sorted(acc)
            per_gal_null[lab] = dict(names=names,
                                     mean_slope=[float(np.mean(acc[n])) for n in names],
                                     n_runs=[len(acc[n]) for n in names])
            out["null"][lab]["per_gal_sd_of_slopes_mean"] = float(
                np.std([np.mean(v) for v in acc.values()], ddof=1))
            out["null"][lab]["galaxies_always_retained"] = int(
                sum(1 for v in acc.values() if len(v) == nsim))

    # correlation of the null's per-galaxy expected slope with the observed one
    obs = {p["name"]: p["slope"] for p in collect(rows, "real", return_per_gal=True)["per_gal"]}
    out["null_predicts_galaxy"] = {}
    for lab, d in per_gal_null.items():
        nm = [n for n in d["names"] if n in obs]
        a = np.array([obs[n] for n in nm])
        b = np.array([d["mean_slope"][d["names"].index(n)] for n in nm])
        out["null_predicts_galaxy"][lab] = dict(
            n=len(nm), corr=float(np.corrcoef(a, b)[0, 1]),
            ols=[float(x) for x in np.polyfit(b, a, 1)],
            mean_obs=float(a.mean()), mean_null=float(b.mean()))

    # ---------------- 2. SB re-ordering with the observed Vobs --------------
    perm = {}
    for mode in ("shuffle", "reverse", "transplant"):
        runs = [collect(rows, "real", seed=500 + i, noise=False, sb_mode=mode)
                for i in range(200)]
        perm[mode] = summarise(runs)
        perm[mode]["unweighted_mean_values"] = [r["unweighted_mean"] for r in runs][:200]
    out["sb_permutation"] = perm

    # cross-check: null law + shuffled SB (the slope should vanish -> the
    # negative slope needs the SB-gbar association, not the machinery)
    runs = [collect(rows, "a0line", seed=700 + i, noise=True, sb_mode="shuffle")
            for i in range(150)]
    out["null_a0line_shuffled_SB"] = summarise(runs)

    # ---------------- 3. cut ablations, real vs null -----------------------
    abl = {}
    for lab, kw in (("baseline", {}),
                    ("nmin3", dict(nmin=3)),
                    ("nmin5", dict(nmin=5)),
                    ("nmin6", dict(nmin=6)),
                    ("sbsig0", dict(sbsig_min=0.0)),
                    ("sb_floor", dict(sb_floor=True)),
                    ("no_pos_cut", dict(drop_pos=True))):
        r_real = collect(rows, "real", **kw)
        r_n = [collect(rows, "a0line", seed=1100 + i, noise=True, **kw) for i in range(150)]
        r_s = [collect(rows, "simplemu", seed=1300 + i, noise=True, **kw) for i in range(150)]
        abl[lab] = dict(
            real=dict(n_gal=r_real["n_gal"], n_pts=r_real["n_pts"],
                      unweighted_mean=r_real["unweighted_mean"],
                      unweighted_se=r_real["unweighted_se"],
                      pooled_fe=r_real["pooled_fe"], median=r_real["median"]),
            a0line=dict(unweighted_mean=float(np.mean([r["unweighted_mean"] for r in r_n])),
                        unweighted_se=float(np.std([r["unweighted_mean"] for r in r_n], ddof=1)),
                        pooled_fe=float(np.mean([r["pooled_fe"] for r in r_n])),
                        median=float(np.mean([r["median"] for r in r_n])),
                        n_gal=float(np.mean([r["n_gal"] for r in r_n])),
                        n_pts=float(np.mean([r["n_pts"] for r in r_n]))),
            simplemu=dict(unweighted_mean=float(np.mean([r["unweighted_mean"] for r in r_s])),
                          unweighted_se=float(np.std([r["unweighted_mean"] for r in r_s], ddof=1)),
                          pooled_fe=float(np.mean([r["pooled_fe"] for r in r_s])),
                          median=float(np.mean([r["median"] for r in r_s])),
                          n_gal=float(np.mean([r["n_gal"] for r in r_s])),
                          n_pts=float(np.mean([r["n_pts"] for r in r_s]))))
    out["cut_ablation"] = abl

    json.dump(out, open(os.path.join(HERE, "r7_null.json"), "w"), indent=1, default=float)

    # ---------------- report ----------------------------------------------
    print("REAL        ", json.dumps({k: round(real[k], 4) for k in
                                      ("unweighted_mean", "pooled_fe", "median", "n_weighted",
                                       "ivw_mean", "random_effects_mean", "Q", "sd_slopes",
                                       "neg_frac", "median_se_per_gal", "n_gal", "n_pts")}))
    for lab in configs:
        d = out["null"][lab]
        if "unweighted_mean" not in d:
            continue
        print(f"{lab:20s} unw {d['unweighted_mean']['mean']:+.4f}"
              f" (sd {d['unweighted_mean']['sd']:.4f}; 5-95 "
              f"{d['unweighted_mean']['p05']:+.4f}..{d['unweighted_mean']['p95']:+.4f})"
              f" | med {d['median']['mean']:+.4f}"
              f" | FE {d['pooled_fe']['mean']:+.4f}"
              f" | nw {d['n_weighted']['mean']:+.4f}"
              f" | IVW {d['ivw_mean']['mean']:+.4f}"
              f" | RE {d['random_effects_mean']['mean']:+.4f}+-{d['random_effects_se']['mean']:.4f}"
              f" | Q {d['Q']['mean']:.0f} | SD {d['sd_slopes']['mean']:.3f}"
              f" | neg {d['neg_frac']['mean']*100:.1f}% | se {d['median_se_per_gal']['mean']:.3f}"
              f" | n {d['n_gal']['mean']:.0f}/{d['n_pts']['mean']:.0f}")
    print("\nNULL PREDICTS GALAXY", json.dumps(out["null_predicts_galaxy"], indent=1))
    print("\nSB PERMUTATION")
    for m in ("shuffle", "reverse", "transplant"):
        d = perm[m]["unweighted_mean"]
        print(f"  {m:11s} {d['mean']:+.4f} (sd {d['sd']:.4f})  FE {perm[m]['pooled_fe']['mean']:+.4f}"
              f"  med {perm[m]['median']['mean']:+.4f}")
    print("  null a0line + shuffled SB:", round(out["null_a0line_shuffled_SB"]["unweighted_mean"]["mean"], 4),
          "FE", round(out["null_a0line_shuffled_SB"]["pooled_fe"]["mean"], 4))
    print("\nCUT ABLATION real / a0line / simplemu")
    for k, v in abl.items():
        print(f"  {k:12s} {v['real']['unweighted_mean']:+.4f} | {v['a0line']['unweighted_mean']:+.4f}"
              f" | {v['simplemu']['unweighted_mean']:+.4f}   (FE {v['real']['pooled_fe']:+.4f}"
              f" | {v['a0line']['pooled_fe']:+.4f} | {v['simplemu']['pooled_fe']:+.4f})"
              f"   n={v['real']['n_gal']}/{v['a0line']['n_gal']:.0f}")


if __name__ == "__main__":
    main()

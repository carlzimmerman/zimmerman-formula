#!/usr/bin/env python3
"""R5f — FORWARD-MODEL ZOO: which generator reproduces the observed vector?

Observable vector (all measured on the same 152/153 galaxies, same estimator):
    med    SBeff slope of the per-galaxy median log10 a0_eff      +0.082 +- 0.039
    out    SBeff slope of the outermost-point value (record)      +0.121 +- 0.034
    sR     mean within-galaxy slope of log10 a0_eff vs log10 R    +0.233 +- 0.058
    R*     SBeff slope at fixed absolute radius (0.5 ... 8 kpc)
    F*     SBeff slope at fixed R/Rdisk (1, 2, 3)

Generators (Vobs always from the a0-line on the generator's gbar, so the true law is
exactly constant a0 and every deviation is baryonic):
    NULL      gbar_true = gbar_assumed
    SBEFF(c)  stellar gbar x (1 + c*(log SBeff - <log SBeff>))
    RAD(eps)  stellar gbar x (1 + eps*(log R - log 3 kpc))
    RD(eps)   stellar gbar x (1 + eps*log(R/Rdisk))
    MIX       SBEFF(c) x RD(eps)
Noise: Gaussian in Vobs with SD = k*eV, k in {0,1,2,3}; the fixed-radius statistics carry
a measurable estimator bias at small R which is quantified by the NULL rows.
Information only; no gate word; footings never pooled.
"""
import json

import numpy as np

import r5lib as L

UD, UB = 0.5, 0.7
OUT = {}
ABSR = (0.5, 0.8, 1.2, 2.0, 3.0, 5.0, 8.0)
FDR = (1.0, 2.0, 3.0)


def make_gen(kind, c=0.0, eps=0.0, lsb0=2.05):
    def gen(d):
        lsb = np.log10(d["SBeff"])
        fac = 1.0
        if kind in ("sbeff", "mix"):
            fac = fac * (1 + c * (lsb - lsb0))
        if kind in ("rad", "mix"):
            fac = fac * (1 + eps * (np.log10(d["R"]) - np.log10(3.0)))
        if kind == "rd":
            fac = fac * (1 + eps * np.log10(d["R"] / d["Rdisk"]))
        fac = np.maximum(fac, 0.05)   # a physical M/L factor is positive; keeps the a0-line real
        return (d["Vg"] ** 2 + fac * (UD * d["Vd"] ** 2 + UB * d["Vb"] ** 2)) * 1e6 / (d["R"] * L.KPC)
    return gen


def vector(kind, c=0.0, eps=0.0, k=0.0, seed=1):
    rng = np.random.default_rng(seed)
    rows = L.synthetic_rows(gen=make_gen(kind, c, eps), noise=k, rng=rng)
    lsb = np.array([r["lsb"] for r in rows])
    la = np.array([np.median(r["la"]) for r in rows])
    lao = np.array([r["la"][-1] for r in rows])
    sR = np.array([L.ols(r["lr"], r["la"])[0] for r in rows])
    v = dict(n=len(rows), med=L.ols(lsb, la)[0], out=L.ols(lsb, lao)[0], sR=float(sR.mean()))
    for x in ABSR:
        v["A%.1f" % x] = L.fixed_r_slope(rows, np.log10(x), "abs")["slope"]
    for x in FDR:
        v["F%.0f" % x] = L.fixed_r_slope(rows, np.log10(x), "rd")["slope"]
    return v


DATA = dict(med=0.082, out=0.121, sR=0.233,
            **{"A%.1f" % x: y for x, y in zip(ABSR, (0.664, 0.442, 0.220, 0.069, -0.033, -0.030, 0.016))},
            **{"F%.0f" % x: y for x, y in zip(FDR, (0.105, 0.060, 0.073))})
ERR = dict(med=0.039, out=0.034, sR=0.058,
           **{"A%.1f" % x: y for x, y in zip(ABSR, (0.115, 0.097, 0.094, 0.071, 0.057, 0.049, 0.052))},
           **{"F%.0f" % x: y for x, y in zip(FDR, (0.066, 0.049, 0.039))})


def main():
    keys = list(DATA)
    print("data vector:", {k: round(v, 3) for k, v in DATA.items()})

    # ---- estimator bias of the fixed-radius statistics: null at k = 0,1,2,3 ----
    nulls = {}
    for k in (0.0, 1.0, 2.0, 3.0):
        vs = [vector("null", k=k, seed=100 + t) for t in range(1 if k == 0 else 25)]
        agg = {}
        for kk in keys:
            vals = np.array([v[kk] for v in vs], float)
            vals = vals[np.isfinite(vals)]
            agg[kk] = dict(mean=float(vals.mean()), sd=float(vals.std(ddof=1)) if len(vals) > 1 else 0.0)
        nulls["k%g" % k] = agg
        print("NULL k=%g:" % k, {kk: round(agg[kk]["mean"], 3) for kk in keys})
    OUT["null"] = nulls

    # ---- single-parameter generators ----
    zoo = {}
    for tag, kind, c, eps in (("SBEFF c=0.05", "sbeff", 0.05, 0.0),
                              ("SBEFF c=0.10", "sbeff", 0.10, 0.0),
                              ("SBEFF c=0.15", "sbeff", 0.15, 0.0),
                              ("RAD eps=0.2", "rad", 0.0, 0.20),
                              ("RAD eps=0.4", "rad", 0.0, 0.40),
                              ("RD eps=0.3", "rd", 0.0, 0.30),
                              ("RD eps=0.6", "rd", 0.0, 0.60)):
        vs = [vector(kind, c, eps, k=1.0, seed=200 + t) for t in range(12)]
        v = {kk: float(np.nanmean([x[kk] for x in vs])) for kk in keys}
        # chi2 against data with the null (k=1) bias removed from the fixed-radius rows
        chi2 = 0.0
        for kk in keys:
            pred = v[kk] - (nulls["k1"][kk]["mean"] if kk[0] in "AF" else 0.0)
            chi2 += ((DATA[kk] - pred) / ERR[kk]) ** 2
        zoo[tag] = dict(v=v, chi2=chi2)
        print("%-14s med %+.3f out %+.3f sR %+.3f  A0.5 %+.2f A3 %+.2f  F1 %+.2f  chi2 %.1f"
              % (tag, v["med"], v["out"], v["sR"], v["A0.5"], v["A3.0"], v["F1"], chi2))
    OUT["zoo"] = zoo

    # ---- two-parameter MIX(c, eps_Rd) grid ----
    best = []
    for c in (0.0, 0.05, 0.10, 0.15):
        for eps in (0.0, 0.2, 0.4, 0.6):
            vs = [vector("mix", c=c, eps=0.0, k=1.0, seed=300 + t) for t in range(4)]  # placeholder
            # MIX above multiplies a RAD (absolute) factor; build RD explicitly instead
            def gen_mix(d, c=c, eps=eps):
                lsb = np.log10(d["SBeff"])
                fac = (1 + c * (lsb - 2.05)) * (1 + eps * np.log10(d["R"] / d["Rdisk"]))
                fac = np.maximum(fac, 0.05)
                return ((d["Vg"] ** 2 + fac * (UD * d["Vd"] ** 2 + UB * d["Vb"] ** 2))
                        * 1e6 / (d["R"] * L.KPC))
            vv = []
            for t in range(4):
                rows = L.synthetic_rows(gen=gen_mix, noise=1.0, rng=np.random.default_rng(400 + t))
                lsb = np.array([r["lsb"] for r in rows])
                la = np.array([np.median(r["la"]) for r in rows])
                lao = np.array([r["la"][-1] for r in rows])
                sR = np.array([L.ols(r["lr"], r["la"])[0] for r in rows])
                d_ = dict(med=L.ols(lsb, la)[0], out=L.ols(lsb, lao)[0], sR=float(sR.mean()))
                for x in ABSR:
                    d_["A%.1f" % x] = L.fixed_r_slope(rows, np.log10(x), "abs")["slope"]
                for x in FDR:
                    d_["F%.0f" % x] = L.fixed_r_slope(rows, np.log10(x), "rd")["slope"]
                vv.append(d_)
            v = {kk: float(np.nanmean([x[kk] for x in vv])) for kk in keys}
            chi2 = 0.0
            for kk in keys:
                pred = v[kk] - (nulls["k1"][kk]["mean"] if kk[0] in "AF" else 0.0)
                chi2 += ((DATA[kk] - pred) / ERR[kk]) ** 2
            best.append((chi2, c, eps, v))
            print("MIX c=%.2f eps=%.1f  med %+.3f out %+.3f sR %+.3f A0.5 %+.2f A3 %+.2f F1 %+.2f chi2 %.1f"
                  % (c, eps, v["med"], v["out"], v["sR"], v["A0.5"], v["A3.0"], v["F1"], chi2))
    best.sort(key=lambda z: z[0])
    OUT["mix_grid"] = [dict(chi2=b[0], c=b[1], eps=b[2], v=b[3]) for b in best]
    print("\nbest MIX: chi2 %.1f / %d dof  c=%.2f eps=%.1f" % (best[0][0], len(keys) - 2, best[0][1], best[0][2]))
    for kk in keys:
        pred = best[0][3][kk] - (nulls["k1"][kk]["mean"] if kk[0] in "AF" else 0.0)
        print("   %-5s data %+.3f+-%.3f model %+.3f pull %+.1f"
              % (kk, DATA[kk], ERR[kk], pred, (DATA[kk] - pred) / ERR[kk]))

    json.dump(OUT, open("r5f_models.json", "w"), indent=1)


if __name__ == "__main__":
    main()

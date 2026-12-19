#!/usr/bin/env python3
"""R5b — NULL TEST: what within-galaxy radial gradient of the form-B estimator is
expected when the true law is constant a0?

Generators (all use the REAL baryonic arrays R, Vgas, Vdisk, Vbul and the REAL error
bars eV from the SPARC rotmod files; only Vobs is synthetic):
  a0line      : gobs^2 - gbar^2 = a0 gbar   (== form-B; estimator returns a0 exactly)
  simple      : gobs = gbar/(1-exp(-sqrt(gbar/a0)))   (wrong-interpolation control)
Noise: Gaussian in Vobs with SD = s * eV, s in {0, 1, 2}.
Statistic: identical to R3/R4 (a0_eff>0 cut, per-galaxy OLS of log10 a0_eff on log10 R,
per-galaxy median la, SBeff regressions, per-galaxy-sR radial correction).

Information only; no gate word; footings never pooled.
"""
import json
import sys

import numpy as np
from scipy import stats

import r5lib as L

NREAL = int(sys.argv[1]) if len(sys.argv) > 1 else 400
A0 = L.A0


def galaxy_arrays():
    """Real (R, eV, gbar, SBeff) tuples for the 153 baseline galaxies."""
    mst, rec, names = L.load_baseline()
    G = []
    for g in names:
        P = L.read_points(g)
        if P is None:
            continue
        R, Vo, eV, Vg, Vd, Vb, SBd, SBb = P.T
        gbar = L.gbars(R, Vg, Vd, Vb)
        G.append(dict(name=g, R=R, eV=eV, gbar=gbar, SBeff=mst[g]["SBeff"],
                      Q=mst[g]["Q"]))
    return G


def one_catalog(G, gen, noise, rng, coherent=0.0):
    rows = []
    for d in G:
        R, gbar, eV = d["R"], d["gbar"], d["eV"]
        gobs = gen(gbar, A0)
        Vo = np.sqrt(gobs * R * L.KPC / 1e6)
        if coherent > 0:
            # inclination/distance-like error: one multiplicative factor per galaxy,
            # common to every radius (produces no within-galaxy trend by construction)
            Vo = Vo * (1.0 + coherent * rng.standard_normal())
        if noise > 0:
            Vo = Vo + noise * eV * rng.standard_normal(len(Vo))
        a = L.a0eff(L.gobss(R, Vo), gbar)
        m = (a > 0) & (R > 0) & (gbar > 0) & np.isfinite(a)
        n = int(m.sum())
        if n < 4:
            continue
        lr = np.log10(R[m]); la = np.log10(a[m])
        sR, seR = L.ols(lr, la)
        rows.append(dict(name=d["name"], n=n, sR=sR, la_med=float(np.median(la)),
                         la_mean=float(np.mean(la)), la_outer=float(la[-1]),
                         rmed=float(np.median(lr)), SBeff=d["SBeff"], Q=d["Q"],
                         npts=int(len(R))))
    return rows


def summarise(rows):
    if len(rows) < 20:
        return dict(n=len(rows))
    lsb = np.log10(L.arr(rows, "SBeff"))
    sR = L.arr(rows, "sR")
    rmed = L.arr(rows, "rmed")
    la_med = L.arr(rows, "la_med")
    out = dict(n=len(rows),
               sR_mean=float(sR.mean()),
               sR_sd=float(sR.std(ddof=1)),
               sR_median=float(np.median(sR)),
               frac_pos=float((sR > 0).mean()))
    for k, v in (("med", la_med), ("outer", L.arr(rows, "la_outer")),
                 ("mean", L.arr(rows, "la_mean"))):
        s, se = L.ols(lsb, v)
        out["slope_" + k] = s
        out["se_" + k] = se
    s, se = L.ols(lsb, la_med - sR * (rmed - rmed.mean()))
    out["slope_corr"] = s
    out["se_corr"] = se
    out["collapse"] = out["slope_med"] - s
    # correlation sR vs correction weight
    out["r_sR_weight"] = float(np.corrcoef(sR, rmed - rmed.mean())[0, 1])
    return out


def run(G, gen, noise, nreal, rng):
    S = [summarise(one_catalog(G, gen, noise, rng)) for _ in range(nreal)]
    S = [s for s in S if "sR_mean" in s]
    keys = [k for k in S[0] if k not in ("n",)]
    agg = dict(nreal=len(S), n_gal=int(np.median([s["n"] for s in S])))
    for k in keys:
        v = np.array([s[k] for s in S])
        agg[k] = dict(mean=float(np.nanmean(v)), sd=float(np.nanstd(v, ddof=1)),
                      q16=float(np.nanquantile(v, .16)), q84=float(np.nanquantile(v, .84)))
    return agg, S


def main():
    G = galaxy_arrays()
    rng = np.random.default_rng(20261219)
    out = {"n_galaxies": len(G), "nreal": NREAL,
           "note": "Vobs synthetic from the stated generator; baryons and eV are real"}
    # 0) algebra self-check: noiseless a0-line must return a0 exactly
    chk = []
    for d in G:
        gobs = L.vobs_from_a0line(d["gbar"], A0)
        a = L.a0eff(gobs, d["gbar"])
        chk.append(np.max(np.abs(a / A0 - 1.0)))
    out["algebra_max_rel_err"] = float(np.max(chk))

    cases = [("a0line_noiseless", L.vobs_from_a0line, 0.0),
             ("a0line_noise1", L.vobs_from_a0line, 1.0),
             ("a0line_noise2", L.vobs_from_a0line, 2.0),
             ("a0line_noise3", L.vobs_from_a0line, 3.0),
             ("simple_noiseless", L.vobs_from_simple_mu, 0.0),
             ("simple_noise1", L.vobs_from_simple_mu, 1.0)]
    # coherent (inclination-like) multiplicative error, no per-point noise: must give sR=0
    agg, _ = run(G, L.vobs_from_a0line, 0.0, 40, rng)
    coh = [summarise(one_catalog(G, L.vobs_from_a0line, 0.0, rng, coherent=0.06))
           for _ in range(40)]
    coh = [c for c in coh if "sR_mean" in c]
    out["a0line_coherent6pct"] = dict(
        nreal=len(coh),
        sR_mean=dict(mean=float(np.mean([c["sR_mean"] for c in coh])),
                     sd=float(np.std([c["sR_mean"] for c in coh], ddof=1))),
        sR_sd=dict(mean=float(np.mean([c["sR_sd"] for c in coh])),
                   sd=float(np.std([c["sR_sd"] for c in coh], ddof=1))),
        slope_med=dict(mean=float(np.mean([c["slope_med"] for c in coh])),
                       sd=float(np.std([c["slope_med"] for c in coh], ddof=1))))
    print("a0line_coherent6pct", {k: v["mean"] for k, v in out["a0line_coherent6pct"].items()
                                  if isinstance(v, dict)})
    for tag, gen, noise in cases:
        agg, S = run(G, gen, noise, NREAL if noise > 0 else 1, rng)
        out[tag] = agg
        if noise > 0:
            # distribution of per-galaxy sR pooled over realisations (for a KS test
            # against the observed 152 values)
            pool = np.concatenate([np.array([r["sR"] for r in one_catalog(G, gen, noise, rng)])
                                   for _ in range(80)])
            out[tag]["sR_pool"] = dict(mean=float(pool.mean()), sd=float(pool.std(ddof=1)),
                                       frac_pos=float((pool > 0).mean()),
                                       n=int(len(pool)))
        print(tag, {k: v for k, v in agg.items() if k in
                    ("n_gal", "sR_mean", "sR_sd", "frac_pos", "slope_med", "slope_outer",
                     "slope_corr", "collapse", "r_sR_weight")})
    json.dump(out, open("r5b_null.json", "w"), indent=1)

    # observed reference
    rows = L.build_sample(nmin=4)
    obs = summarise(rows)
    out["observed"] = obs
    json.dump(out, open("r5b_null.json", "w"), indent=1)
    print("\nOBSERVED", {k: v for k, v in obs.items() if k not in ("se_med", "se_outer", "se_mean", "se_corr")})
    # KS test of the per-galaxy sR distribution against the null
    obs_sR = L.arr(rows, "sR")
    ks = []
    for _ in range(200):
        rr = one_catalog(G, L.vobs_from_a0line, 1.0, rng)
        ks.append(stats.ks_2samp(obs_sR, L.arr(rr, "sR")))
    out["ks_sR_vs_null"] = dict(D=float(np.median([k.statistic for k in ks])),
                                p=float(np.median([k.pvalue for k in ks])),
                                frac_p_gt_05=float(np.mean([k.pvalue > 0.05 for k in ks])))
    print("KS observed sR vs null: D = %.3f, median p = %.2e"
          % (out["ks_sR_vs_null"]["D"], out["ks_sR_vs_null"]["p"]))
    json.dump(out, open("r5b_null.json", "w"), indent=1)

    # where does the observation sit in the null?
    print("\nztable (obs - null_mean)/null_sd")
    for tag, _, noise in cases:
        if noise == 0:
            continue
        for k in ("sR_mean", "slope_med", "slope_outer", "slope_corr", "r_sR_weight"):
            mu = out[tag][k]["mean"]; sd = out[tag][k]["sd"]
            if sd > 0:
                print("  %-16s %-12s obs %+.4f null %+.4f+-%.4f  z %+.2f"
                      % (tag, k, obs[k], mu, sd, (obs[k] - mu) / sd))


if __name__ == "__main__":
    main()

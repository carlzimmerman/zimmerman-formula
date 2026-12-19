#!/usr/bin/env python3
"""R2 — more robustness: alternative surface-density proxies, curvature, measurement error,
block bootstrap.

Writes r2_robustness.json. Information only; no gate word; footings never pooled.
Same estimator as R1: a0_eff/a0 = y R nu (R nu - 1) on the 153 SPARC record rows.
"""
import json
import os
import subprocess

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"],
                      capture_output=True, text=True).stdout.strip()
DATA = os.path.join(ROOT, "qwen_4_push/AGENTS_2026_12_12/QW11_MONKEY_REPIN/pinned/data_v3.json")
MST = os.path.join(ROOT, "closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc/SPARC_Lelli2016c.mrt")


def parse_master():
    out = {}
    for l in open(MST).read().splitlines():
        v = l.split()
        if len(v) < 19:
            continue
        try:
            rec = dict(name=v[0], T=int(v[1]), fD=int(v[4]), Inc=float(v[5]), L=float(v[7]),
                       eL=float(v[8]), Reff=float(v[9]), SBeff=float(v[10]), SBdisk=float(v[12]),
                       MHI=float(v[13]), RHI=float(v[14]), Q=int(v[17]))
            float(rec["SBeff"])
        except Exception:
            continue
        out[v[0]] = rec
    return out


def formb(y, R):
    nu = (1.0 + np.sqrt(1.0 + 4.0 / y)) / 2.0
    return y * R * nu * (R * nu - 1.0)


def ols(x, y):
    n = len(x)
    X = np.column_stack([np.ones(n), x])
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    r = y - X @ b
    s2 = r @ r / (n - 2)
    se = np.sqrt(np.linalg.inv(X.T @ X)[1, 1] * s2)
    return float(b[1]), float(se)


def main():
    d = json.load(open(DATA))
    rows = [r for r in d["canonical"] if r["set"] == "SPARC"]
    mst = parse_master()
    nm = [r["name"] for r in rows]
    y = np.array([r["yN"] for r in rows]); R = np.array([r["R"] for r in rows])
    ys = np.log10(formb(y, R))
    out = {}

    # --- proxies
    proxies = {}
    proxies["SBeff"] = np.array([mst[n]["SBeff"] for n in nm])
    proxies["Sigma_b(v3)"] = np.array([r["Sigma_b"] for r in rows])
    proxies["SBdisk"] = np.array([mst[n]["SBdisk"] for n in nm])
    proxies["Mb/(2piReff^2)"] = np.array([r["Mb_tot"] / (2 * np.pi * (mst[n]["Reff"] * 1e3) ** 2)
                                         for r, n in zip(rows, nm)])
    proxies["MHI/(piRHI^2)"] = np.array([(mst[n]["MHI"] * 1e9 / (np.pi * (mst[n]["RHI"] * 1e3) ** 2))
                                         if mst[n]["RHI"] > 0 else np.nan for n in nm])
    res = {}
    for k, v in proxies.items():
        ok = np.isfinite(v) & (v > 0)
        lx = np.log10(v[ok])
        s, se = ols(lx, ys[ok])
        rr, _ = stats.pearsonr(lx, ys[ok])
        rho, _ = stats.spearmanr(lx, ys[ok])
        res[k] = dict(n=int(ok.sum()), slope=s, se=se, pearson=float(rr), spearman=float(rho))
    out["proxies"] = res
    out["proxy_corr_with_SBeff"] = {}
    for k, v in proxies.items():
        ok = np.isfinite(v) & (v > 0)
        out["proxy_corr_with_SBeff"][k] = float(np.corrcoef(np.log10(v[ok]), np.log10(proxies["SBeff"][ok]))[0, 1])

    # --- curvature (quadratic in log SBeff)
    xs = np.log10(proxies["SBeff"])
    X = np.column_stack([np.ones(len(xs)), xs, xs ** 2])
    b = np.linalg.lstsq(X, ys, rcond=None)[0]
    r = ys - X @ b
    s2 = r @ r / (len(ys) - 3)
    cov = np.linalg.inv(X.T @ X) * s2
    out["quadratic"] = dict(c2=float(b[2]), se_c2=float(np.sqrt(cov[2, 2])),
                            c1=float(b[1]), se_c1=float(np.sqrt(cov[1, 1])))
    # tertile slopes
    o = np.argsort(xs)
    tert = []
    for i in (0, 1, 2):
        idx = o[i * 51:(i + 1) * 51]
        s, se = ols(xs[idx], ys[idx])
        tert.append(dict(lo=float(xs[idx].min()), hi=float(xs[idx].max()), slope=s, se=se))
    out["tertiles"] = tert

    # --- measurement-error attenuation: e(SBeff)/SBeff ~ eL/L (Reff treated exact)
    rel = np.array([mst[n]["eL"] / mst[n]["L"] for n in nm])
    sigx = rel / np.log(10.0)  # error in log10(L) i.e. log10(SBeff) if Reff exact
    var_obs = float(np.var(xs, ddof=1))
    var_err = float(np.mean(sigx ** 2))
    lam = 1.0 - var_err / var_obs
    s, se = ols(xs, ys)
    out["attenuation"] = dict(mean_rel_eL=float(rel.mean()), max_rel_eL=float(rel.max()),
                              var_obs=var_obs, var_err=var_err, reliability=lam,
                              slope_ols=s, slope_corrected=s / lam, se_corrected=se / lam)

    # --- block bootstrap by fD class (resample galaxies within each class)
    fD = np.array([mst[n]["fD"] for n in nm])
    rng = np.random.default_rng(7)
    blocks = [np.where(fD == k)[0] for k in np.unique(fD)]
    bs = []
    for _ in range(4000):
        idx = np.concatenate([rng.choice(b, len(b), replace=True) for b in blocks])
        bs.append(ols(xs[idx], ys[idx])[0])
    out["block_boot_fD"] = [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]
    # block bootstrap by T quartile-ish bins
    T = np.array([mst[n]["T"] for n in nm])
    tb = [np.where((T >= a) & (T < b))[0] for a, b in ((0, 4), (4, 6), (6, 8), (8, 12))]
    tb = [b for b in tb if len(b)]
    bs = []
    for _ in range(4000):
        idx = np.concatenate([rng.choice(b, len(b), replace=True) for b in tb])
        bs.append(ols(xs[idx], ys[idx])[0])
    out["block_boot_T"] = [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]

    # --- partial correlation controlling log Mb
    lmb = np.log10(np.array([r["Mb_tot"] for r in rows]))
    def resid(a, b):
        bb = np.polyfit(b, a, 1)
        return a - np.polyval(bb, b)
    pr = np.corrcoef(resid(xs, lmb), resid(ys, lmb))[0, 1]
    out["partial_r_SBeff_given_lMb"] = float(pr)

    json.dump(out, open(os.path.join(HERE, "r2_robustness.json"), "w"), indent=1)
    for k, v in out["proxies"].items():
        print(f"{k:18s} n={v['n']} slope={v['slope']:+.4f} se={v['se']:.4f} r={v['pearson']:+.3f}")
    print("corr with SBeff:", out["proxy_corr_with_SBeff"])
    print("quadratic:", out["quadratic"])
    print("tertiles:", out["tertiles"])
    print("attenuation:", out["attenuation"])
    print("block boot fD:", out["block_boot_fD"], "T:", out["block_boot_T"])
    print("partial r(SBeff | lMb):", out["partial_r_SBeff_given_lMb"])


if __name__ == "__main__":
    main()

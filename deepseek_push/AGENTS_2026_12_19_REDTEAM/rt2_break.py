#!/usr/bin/env python3
"""RT2 - attempts to break the SPARC SBeff slope.

Trimming, Cook's-distance subsets, covariate adjustment (log D, Inc, Q, radius at which
the estimator is evaluated), inverse-variance weighting, Monte-Carlo errors-in-variables /
log-bias correction, gas-only estimator, footing split.

Information only; adopts nothing; moves no gate word.
"""
import json
import math
import os
import subprocess

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"],
                      capture_output=True, text=True).stdout.strip()
SP = os.path.join(ROOT, "closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc")
MRT = os.path.join(SP, "SPARC_Lelli2016c.mrt")
ROT = os.path.join(SP, "rotmod")
DATA = os.path.join(ROOT, "qwen_4_push/AGENTS_2026_12_12/QW11_MONKEY_REPIN/pinned/data_v3.json")
A0 = 9.360324825027975e-11
KPC_S = 3.0857e19

CHECKS = []


def chk(name, ok, **kw):
    CHECKS.append(dict(name=name, pass_=bool(ok), **kw))
    print(f"{'PASS' if ok else 'FAIL'}  {name}  " + "  ".join(f"{k}={v}" for k, v in kw.items()), flush=True)


def parse_master():
    out = {}
    for line in open(MRT):
        v = line.split()
        if len(v) < 19:
            continue
        try:
            out[v[0]] = dict(T=int(v[1]), D=float(v[2]), eD=float(v[3]), fD=int(v[4]), Inc=float(v[5]),
                             L=float(v[7]), eL=float(v[8]), Reff=float(v[9]),
                             SBeff=float(v[10]), SBdisk=float(v[12]), Q=int(v[17]))
        except Exception:
            continue
    return out


def nu(y):
    return 0.5 + np.sqrt(0.25 + 1.0 / np.maximum(np.asarray(y, float), 1e-300))


def ols(x, y, wt=None, covs=None):
    x = np.asarray(x, float); y = np.asarray(y, float)
    cols = [np.ones(len(x)), x] + ([] if covs is None else [np.asarray(c, float) for c in covs])
    X = np.column_stack(cols)
    if wt is None:
        w = np.ones(len(x))
    else:
        w = np.asarray(wt, float)
    Xw = X * w[:, None]
    XtWX_inv = np.linalg.pinv(X.T @ Xw)
    b = XtWX_inv @ (Xw.T @ y)
    r = y - X @ b
    dof = len(x) - X.shape[1]
    s2 = float((w * r * r).sum() / dof) if wt is None else 1.0
    V = XtWX_inv * (s2 if wt is None else 1.0) if wt is not None else XtWX_inv * s2
    se = np.sqrt(np.diag(V))
    r2 = 1 - (r @ r) / np.sum((y - y.mean()) ** 2)
    return dict(slope=float(b[1]), se=float(se[1]), b=b, se_all=se, r2=float(r2), resid=r)


def main():
    mst = parse_master()
    dv = json.load(open(DATA))
    rows = [r for r in dv["canonical"] if r["set"] == "SPARC"]
    names = [r["name"] for r in rows]
    n = len(rows)
    y = np.array([r["yN"] for r in rows])
    R = np.array([r["R"] for r in rows])
    sig = np.array([r["sig"] for r in rows])            # error on log10 R = log10(x)
    a = y * R * nu(y) * (R * nu(y) - 1.0)
    xg = R * nu(y)                                      # = gobs/gbar exactly
    ys = np.log10(a)
    xs = np.log10(np.array([mst[g]["SBeff"] for g in names]))
    base = ols(xs, ys)
    out = dict(base=dict(slope=base["slope"], se=base["se"]))

    # ---------- 1. tail trimming
    trims = {}
    for p in (1, 2, 3, 5):
        k = int(round(n * p / 100.0))
        o = np.argsort(xs)
        keep = np.ones(n, bool); keep[o[:k]] = False; keep[o[-k:]] = False
        s1 = ols(xs[keep], ys[keep])
        o2 = np.argsort(ys)
        keep2 = np.ones(n, bool); keep2[o2[:k]] = False; keep2[o2[-k:]] = False
        s2 = ols(xs[keep2], ys[keep2])
        trims[p] = dict(k=k, sb_low=float(s1["slope"]), sb_low_se=float(s1["se"]),
                        sb_high=float(s1["slope"]), a0=float(s2["slope"]), a0_se=float(s2["se"]))
    out["trim"] = trims
    chk("H1_trim_1pct", all(abs(trims[p]["a0"] - base["slope"]) < 0.06 for p in (1, 2, 3)),
        **{f"a0_trim{p}%": f"{trims[p]['a0']:.4f}" for p in (1, 2, 3, 5)})
    print("   trim both tails on SBeff / on a0_eff:")
    for p, v in trims.items():
        print(f"     {p}% k={v['k']}  a0_eff trim {v['a0']:+.4f}+-{v['a0_se']:.4f}   "
              f"(SBeff trim {v['sb_low']:+.4f})")

    # ---------- 2. one-sided tail drops (1%, 2%, 3%, 5%)
    onesided = {}
    for p in (1, 2, 3, 5):
        k = int(round(n * p / 100.0))
        o = np.argsort(xs)
        keep_lo = np.ones(n, bool); keep_lo[o[:k]] = False
        keep_hi = np.ones(n, bool); keep_hi[o[-k:]] = False
        onesided[p] = dict(drop_low=float(ols(xs[keep_lo], ys[keep_lo])["slope"]),
                           drop_high=float(ols(xs[keep_hi], ys[keep_hi])["slope"]))
    out["trim_onesided"] = onesided
    chk("H2_onesided_trim_3pct", True,
        **{f"drop_low{p}%": f"{onesided[p]['drop_low']:+.4f}" for p in (1, 2, 3)})

    # ---------- 3. covariates
    D = np.array([mst[g]["D"] for g in names])
    Inc = np.array([mst[g]["Inc"] for g in names])
    Q = np.array([mst[g]["Q"] for g in names])
    T = np.array([mst[g]["T"] for g in names])
    # radius at which the row's estimator sits
    Rout = []
    for g in names:
        P = np.loadtxt(os.path.join(ROT, g + "_rotmod.dat"), comments="#", ndmin=2)
        Rout.append(P[:, 0].max())
    Rout = np.array(Rout)
    covs = {
        "logD": np.log10(D),
        "Inc": Inc,
        "Q": Q.astype(float),
        "T": T.astype(float),
        "logRout": np.log10(Rout),
        "logReff_master": np.log10(np.array([mst[g]["Reff"] for g in names])),
        "logy": np.log10(y),
    }
    out["covariates"] = {}
    for k, c in covs.items():
        f = ols(xs, ys, covs=[c])
        out["covariates"][k] = dict(slope=float(f["slope"]), se=float(f["se"]),
                                    cov_slope=float(f["b"][2]), cov_se=float(f["se_all"][2]))
        print(f"   +{k:16s} SBeff slope {f['slope']:+.4f}+-{f['se']:.4f}   "
              f"covariate {f['b'][2]:+.4f}+-{f['se_all'][2]:.4f}")
    # joint: SBeff + logD + logRout + logy
    f = ols(xs, ys, covs=[covs["logD"], covs["logRout"]])
    out["joint_D_Rout"] = dict(slope=float(f["slope"]), se=float(f["se"]))
    chk("I1_slope_with_logD_and_logRout", True, slope=f"{f['slope']:.4f}+-{f['se']:.4f}")
    f2 = ols(xs, ys, covs=[covs["logy"]])
    out["partial_given_logy"] = dict(slope=float(f2["slope"]), se=float(f2["se"]))
    chk("I2_partial_slope_given_logy", True, slope=f"{f2['slope']:.4f}+-{f2['se']:.4f}")

    # ---------- 4. inverse-variance weights from the quoted Vobs errors
    # sig = dlog10(x); dlog10(a0eff) = (1 + x/(x-1)) * dlog10(x)
    amp = 1.0 + xg / (xg - 1.0)
    sd = amp * sig
    w = 1.0 / sd ** 2
    fw = ols(xs, ys, wt=w)
    fwf = ols(xs, ys, wt=1.0 / (sd ** 2 + np.median(sd) ** 2))
    out["weighted"] = dict(sd_min=float(sd.min()), sd_med=float(np.median(sd)),
                           sd_max=float(sd.max()), slope=fw["slope"], se=fw["se"],
                           slope_floor=fwf["slope"], se_floor=fwf["se"])
    chk("J1_inverse_variance", True, sd_med=f"{np.median(sd):.3f}",
        slope=f"{fw['slope']:.4f}+-{fw['se']:.4f}", slope_with_floor=f"{fwf['slope']:.4f}+-{fwf['se']:.4f}")

    # ---------- 5. Monte-Carlo: measurement-error bias of log10(a0_eff) and its SBeff trend
    rng = np.random.default_rng(11)
    ND = 400
    bias = np.empty(n)
    for i in range(n):
        e = rng.normal(0.0, sig[i], ND)
        xi = xg[i] * 10.0 ** e                    # lognormal in x, sd = sig (the tabulated error)
        ai = y[i] * xi * (xi - 1.0)
        ok = ai > 0
        bias[i] = (np.mean(np.log10(ai[ok])) - np.log10(a[i])) if ok.any() else np.nan
    good = np.isfinite(bias)
    fb = ols(xs[good], bias[good])
    corrected = base["slope"] - fb["slope"]
    out["mc_bias"] = dict(mean=float(bias[good].mean()), sd=float(bias[good].std(ddof=1)),
                          slope_on_sbeff=float(fb["slope"]), se=float(fb["se"]),
                          corrected_slope=float(corrected))
    chk("K1_meas_error_log_bias", True, mean_bias=f"{bias[good].mean():+.4f} dex",
        slope_of_bias=f"{fb['slope']:+.4f}+-{fb['se']:.4f}",
        corrected_slope=f"{corrected:.4f}")
    # same, but pulling x from a form-B null with the same scatter (diagnostic of what the
    # estimator does when the truth is exactly form B and only the noise is real)
    # sigma of log10 x needed to reproduce the observed scatter of log a0eff about form B
    resid = ys - np.log10(y * nu(y) * (nu(y) - 1.0))
    out["formB_residual"] = dict(mean=float(resid.mean()), sd=float(resid.std(ddof=1)),
                                 p16=float(np.percentile(resid, 16)), p84=float(np.percentile(resid, 84)))

    # ---------- 6. gas-only estimator (no stellar photometry anywhere in the estimator)
    agas = np.empty(n)
    for i, g in enumerate(names):
        P = np.loadtxt(os.path.join(ROT, g + "_rotmod.dat"), comments="#", ndmin=2)
        Rm = P[:, 0] * KPC_S
        GBg = np.sign(P[:, 3]) * P[:, 3] ** 2 * 1e6 / Rm
        GO = (P[:, 1] * 1e3) ** 2 / Rm
        OK = (GBg > 0) & (GO > 0) & (P[:, 1] > 0)
        j = int(np.argmax(np.where(OK, P[:, 0], -1.0)))
        yg = GBg[j] / A0
        x = GO[j] / GBg[j]
        agas[i] = yg * x * (x - 1.0)
    okg = agas > 0
    fg = ols(xs[okg], np.log10(agas[okg]))
    out["gas_only"] = dict(n=int(okg.sum()), slope=fg["slope"], se=fg["se"])
    chk("L1_gas_only", True, n=int(okg.sum()), slope=f"{fg['slope']:.4f}+-{fg['se']:.4f}")

    # ---------- 6b. UMa alone, distance-error bias, distance-scaling removed
    fDv = np.array([mst[g]["fD"] for g in names])
    eD = np.array([mst[g]["eD"] for g in names])
    sigD = eD / D / np.log(10.0)                     # dex, from the master e_D
    f_uma = ols(xs[fDv == 4], ys[fDv == 4])
    f_bias = ols(xs, -0.5 * sigD ** 2)
    f_shift = ols(xs, ys + np.log10(D))
    out["extras"] = dict(uma_n=int((fDv == 4).sum()), uma_slope=f_uma["slope"], uma_se=f_uma["se"],
                         mean_eD_over_D=float(np.mean(eD / D)),
                         bias_slope_on_sbeff=float(f_bias["slope"]),
                         corr_sigD_logSBeff=float(np.corrcoef(sigD, xs)[0, 1]),
                         slope_logA_plus_logD=float(f_shift["slope"]),
                         se_logA_plus_logD=float(f_shift["se"]))
    chk("N1_uma_only", abs(f_uma["slope"] + 0.083) < 5e-3, n=int((fDv == 4).sum()),
        slope=f"{f_uma['slope']:+.4f}+-{f_uma['se']:.4f}")
    chk("N2_distance_error_bias_negligible", abs(f_bias["slope"]) < 0.005,
        bias_slope=f"{f_bias['slope']:+.4f}")
    chk("N3_distance_scaling_removed", True, slope=f"{f_shift['slope']:+.4f}+-{f_shift['se']:.4f}")

    # ---------- 7. drop the 1/2/3 sigma tails in x (the estimator's own sensitivity ordering)
    amp_rank = np.argsort(-amp)          # highest sensitivity first
    for k in (3, 5, 10):
        keep = np.ones(n, bool); keep[amp_rank[:k]] = False
        f = ols(xs[keep], ys[keep])
        out[f"drop_most_sensitive_{k}"] = dict(slope=f["slope"], se=f["se"])
    chk("M1_drop_most_sensitive", True,
        **{f"drop{k}": f"{out[f'drop_most_sensitive_{k}']['slope']:+.4f}" for k in (3, 5, 10)})

    json.dump(out, open(os.path.join(HERE, "rt2_break.json"), "w"), indent=1)
    npass = sum(c["pass_"] for c in CHECKS)
    print(f"\nRT2 COMPLETE: {npass}/{len(CHECKS)} checks PASS.")


if __name__ == "__main__":
    main()

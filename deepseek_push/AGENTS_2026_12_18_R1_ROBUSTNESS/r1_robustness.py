#!/usr/bin/env python3
"""R1 — robustness of the SPARC SBeff slope (the form-B a0_eff estimator on the 153 record rows).

Writes r1_robustness.json and prints the numbers used in R1_robustness.md. Information only;
no gate word; footings never pooled.

Estimator (SB4 addendum): y = yN = gbar/a0, R = gobs/g_B, nu = (1+sqrt(1+4/y))/2,
a0_eff/a0 = y R nu (R nu - 1).  Old a0-line algebra: a0_eff/a0 = R^2 (1+y) - y.
"""
import json
import os
import subprocess
import sys

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"],
                      capture_output=True, text=True).stdout.strip()
DATA = os.path.join(ROOT, "qwen_4_push/AGENTS_2026_12_12/QW11_MONKEY_REPIN/pinned/data_v3.json")
MST = os.path.join(ROOT, "closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc/SPARC_Lelli2016c.mrt")
A0 = 9.360324825027975e-11
A0A = 1.1312035414413022e-10


def parse_master():
    out = {}
    for l in open(MST).read().splitlines():
        v = l.split()
        if len(v) < 19:
            continue
        try:
            rec = dict(name=v[0], T=int(v[1]), D=float(v[2]), fD=int(v[4]), Inc=float(v[5]),
                       L=float(v[7]), Reff=float(v[9]), SBeff=float(v[10]), SBdisk=float(v[12]),
                       MHI=float(v[13]), Vflat=float(v[15]), Q=int(v[17]))
            float(rec["SBeff"])
        except Exception:
            continue
        out[v[0]] = rec
    return out


def formb(y, R):
    nu = (1.0 + np.sqrt(1.0 + 4.0 / y)) / 2.0
    return y * R * nu * (R * nu - 1.0)


def oldline(y, R):
    return R ** 2 * (1.0 + y) - y


def ols(x, y):
    n = len(x)
    X = np.column_stack([np.ones(n), x])
    XtX_inv = np.linalg.inv(X.T @ X)
    b = XtX_inv @ X.T @ y
    r = y - X @ b
    s2 = r @ r / (n - 2)
    se = np.sqrt(np.diag(XtX_inv) * s2)
    return b[1], se[1], b[0], 1 - (r @ r) / np.sum((y - y.mean()) ** 2)


def boot_slope(x, y, nboot=4000, seed=1):
    rng = np.random.default_rng(seed)
    n = len(x)
    out = []
    for _ in range(nboot):
        i = rng.integers(0, n, n)
        out.append(ols(x[i], y[i])[0])
    return np.percentile(out, [2.5, 97.5])


def main():
    d = json.load(open(DATA))
    rows = [r for r in d["canonical"] if r["set"] == "SPARC"]
    mst = parse_master()
    names = [r["name"] for r in rows]
    miss = [n for n in names if n not in mst]
    out = {"n_rows": len(rows), "missing_master": miss}

    y = np.array([r["yN"] for r in rows])
    R = np.array([r["R"] for r in rows])
    a = formb(y, R)
    xs = np.array([np.log10(mst[r["name"]]["SBeff"]) for r in rows])
    ys = np.log10(a)

    s, se, c, r2 = ols(xs, ys)
    out["ols"] = dict(n=len(xs), slope=float(s), se=float(se), intercept=float(c), r2=float(r2))
    ci = boot_slope(xs, ys)
    out["ols_boot95"] = [float(ci[0]), float(ci[1])]
    rho, prho = stats.spearmanr(xs, ys)
    tau, ptau = stats.kendalltau(xs, ys)
    ts = stats.theilslopes(ys, xs)
    out["spearman"] = dict(rho=float(rho), p=float(prho))
    out["kendall"] = dict(tau=float(tau), p=float(ptau))
    out["theilsen"] = dict(slope=float(ts.slope), lo=float(ts.low_slope), hi=float(ts.high_slope))

    # permutation p
    rng = np.random.default_rng(2)
    perm = np.array([ols(rng.permutation(xs), ys)[0] for _ in range(4000)])
    out["perm_p_two_sided"] = float((np.abs(perm) >= abs(s)).mean())

    # leave-one-out
    loo = []
    for i in range(len(xs)):
        m = np.ones(len(xs), bool)
        m[i] = False
        loo.append(ols(xs[m], ys[m])[0])
    loo = np.array(loo)
    order = np.argsort(-np.abs(loo - s))[:6]
    out["loo"] = dict(min=float(loo.min()), max=float(loo.max()),
                      top=[(names[i], float(loo[i])) for i in order])

    # subsamples
    def sub(mask, label):
        mask = np.asarray(mask, bool)
        if mask.sum() < 8:
            return dict(label=label, n=int(mask.sum()), slope=None, se=None)
        ss, sse, _, _ = ols(xs[mask], ys[mask])
        return dict(label=label, n=int(mask.sum()), slope=float(ss), se=float(sse))

    Q = np.array([mst[n]["Q"] for n in names])
    fD = np.array([mst[n]["fD"] for n in names])
    T = np.array([mst[n]["T"] for n in names])
    fg = np.array([r["fg"] for r in rows])
    subs = [
        sub(np.ones(len(xs), bool), "all"),
        sub(Q == 1, "Q==1 (high quality)"),
        sub(Q == 2, "Q==2"),
        sub(fD == 1, "fD==1 Hubble flow"),
        sub(fD == 2, "fD==2 TRGB"),
        sub(fD != 4, "exclude UMa (fD==4)"),
        sub(fg > 0.5, "gas-rich fg>0.5"),
        sub(fg <= 0.5, "fg<=0.5"),
        sub(T <= 3, "T<=3 (S0-Sb)"),
        sub(T >= 7, "T>=7 (Sd-Im)"),
        sub(xs < np.median(xs), "low-SBeff half"),
        sub(xs >= np.median(xs), "high-SBeff half"),
        sub(xs > np.percentile(xs, 5), "drop 5% lowest SBeff"),
        sub(xs < np.percentile(xs, 95), "drop 5% highest SBeff"),
    ]
    out["subsamples"] = subs

    # robust: winsorized 5% both ends on ys
    yw = ys.copy()
    lo, hi = np.percentile(ys, [5, 95])
    yw = np.clip(yw, lo, hi)
    out["winsor5"] = dict(slope=float(ols(xs, yw)[0]), se=float(ols(xs, yw)[1]))

    # estimator variants: old a0-line, alt footing
    a_old = oldline(y, R)
    good = a_old > 0
    out["oldline"] = dict(n=int(good.sum()),
                          slope=float(ols(xs[good], np.log10(a_old[good]))[0]),
                          se=float(ols(xs[good], np.log10(a_old[good]))[1]))
    y_alt = np.array([r["yN"] for r in d["alt"] if r["set"] == "SPARC"])
    R_alt = np.array([r["R"] for r in d["alt"] if r["set"] == "SPARC"])
    a_alt = formb(y_alt, R_alt)
    out["alt_formb"] = dict(slope=float(ols(xs, np.log10(a_alt))[0]),
                            se=float(ols(xs, np.log10(a_alt))[1]))

    # joint with log Mb (the record's joint fit)
    lmb = np.log10(np.array([r["Mb_tot"] for r in rows]))
    X = np.column_stack([np.ones(len(xs)), xs, lmb])
    b = np.linalg.lstsq(X, ys, rcond=None)[0]
    rr = ys - X @ b
    s2 = rr @ rr / (len(ys) - 3)
    cov = np.linalg.inv(X.T @ X) * s2
    out["joint_lmB"] = dict(b_sbeff=float(b[1]), se_sbeff=float(np.sqrt(cov[1, 1])),
                            b_lmb=float(b[2]), se_lmb=float(np.sqrt(cov[2, 2])))

    json.dump(out, open(os.path.join(HERE, "r1_robustness.json"), "w"), indent=1)
    for k in ("ols", "ols_boot95", "spearman", "kendall", "theilsen", "perm_p_two_sided",
              "winsor5", "oldline", "alt_formb", "joint_lmB"):
        print(k, out[k])
    print("loo min/max", out["loo"]["min"], out["loo"]["max"], out["loo"]["top"])
    for r in subs:
        print(f"  {r['label']:26s} n={r['n']:3d} slope={r['slope']} se={r['se']}")
    print("missing master:", miss)


if __name__ == "__main__":
    main()

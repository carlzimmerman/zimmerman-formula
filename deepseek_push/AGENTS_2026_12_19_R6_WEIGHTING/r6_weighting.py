#!/usr/bin/env python3
"""R6 — two weighting/estimator questions left open by R5 and the ledger:

(A) D1b: the within-galaxy local-SB slope has three numbers — pooled FE -0.0070,
    per-galaxy unweighted mean -0.101, ... compute the full weighting zoo with a
    random-effects estimate and the heterogeneity.
(B) morphology vs SBeff: the joint-fit claim of R5 (slope at fixed T = +0.009 +- 0.074) is
    on la_med (n 152); check the same joint fit on the record's outer-point estimator
    (n 153) and report both, with the collinearity.

Information only; no gate word.
"""
import json
import os
import subprocess

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"],
                      capture_output=True, text=True).stdout.strip()
SP = os.path.join(ROOT, "closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc")
A0 = 9.360324825027975e-11
KPC = 3.0856775814913673e19
UD, UB = 0.5, 0.7


def load():
    dv = json.load(open(os.path.join(ROOT, "qwen_4_push/AGENTS_2026_12_12/QW11_MONKEY_REPIN/pinned/data_v3.json")))
    rows = [r for r in dv["canonical"] if r["set"] == "SPARC"]
    mst = {}
    for l in open(os.path.join(SP, "SPARC_Lelli2016c.mrt")):
        f = l.split()
        if len(f) >= 19:
            try:
                mst[f[0]] = dict(SBeff=float(f[10]), T=float(f[1]), Q=int(f[17]))
            except Exception:
                pass
    return rows, mst


def rotmod(g):
    P = []
    for line in open(os.path.join(SP, "rotmod", g + "_rotmod.dat")):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        if len(f) >= 8:
            P.append([float(x) for x in f[:8]])
    return np.array(P)


def ols(x, y):
    n = len(x)
    X = np.column_stack([np.ones(n), x])
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    r = y - X @ b
    s2 = r @ r / (n - 2)
    se = np.sqrt(np.linalg.inv(X.T @ X)[1, 1] * s2)
    r2 = 1 - (r @ r) / np.sum((y - y.mean()) ** 2)
    return float(b[1]), float(se), float(r2)


def main():
    rows, mst = load()
    out = {}
    # --- per-galaxy within-galaxy SB slopes
    S, N, V, SE = [], [], [], []
    for r in rows:
        g = r["name"]
        P = rotmod(g)
        R, Vo, eV, Vg, Vd, Vb, SBd, SBb = P.T
        gbar = (Vg ** 2 + UD * Vd ** 2 + UB * Vb ** 2) * 1e6 / (R * KPC)
        gobs = Vo ** 2 * 1e6 / (R * KPC)
        a = (gbar / A0) * (gobs / gbar) * (gobs / gbar - 1.0)
        SB = SBd + SBb
        m = (a > 0) & (gbar > 0) & (R > 0) & (SB > 0)
        if m.sum() < 4:
            continue
        lx = np.log10(SB[m]); ly = np.log10(a[m])
        if lx.std() < 0.05:
            continue
        n = len(lx); xm = lx.mean(); ym = ly.mean()
        sxx = ((lx - xm) ** 2).sum()
        b = ((lx - xm) * (ly - ym)).sum() / sxx
        res = ly - (ym + b * (lx - xm))
        s2 = (res ** 2).sum() / (n - 2)
        S.append(b); N.append(n); V.append(lx.var(ddof=1)); SE.append(np.sqrt(s2 / sxx))
    S = np.array(S); N = np.array(N); V = np.array(V); SE = np.array(SE)
    nG = len(S)
    out["D1b"] = dict(n_gal=nG, n_pts=int(N.sum()),
                      unweighted_mean=float(S.mean()),
                      unweighted_se=float(S.std(ddof=1) / np.sqrt(nG)),
                      median=float(np.median(S)),
                      neg_frac=float((S < 0).mean()),
                      sign_p=float(stats.binomtest(int((S < 0).sum()), nG).pvalue),
                      pooled_fe=float((V * N * S).sum() / (V * N).sum()),
                      n_weighted=float((N * S).sum() / N.sum()),
                      ivw_mean=float((S / SE ** 2).sum() / (1 / SE ** 2).sum()),
                      ivw_se=float(np.sqrt(1 / np.sum(1 / SE ** 2))))
    # DerSimonian-Laird random effects on the per-galaxy slopes
    w = 1.0 / SE ** 2
    mu_fe = (w * S).sum() / w.sum()
    Qd = (w * (S - mu_fe) ** 2).sum()
    df = nG - 1
    C = w.sum() - (w ** 2).sum() / w.sum()
    tau2 = max(0.0, (Qd - df) / C)
    wr = 1.0 / (SE ** 2 + tau2)
    mu_re = (wr * S).sum() / wr.sum()
    out["D1b"]["Q"] = float(Qd); out["D1b"]["tau2"] = float(tau2)
    out["D1b"]["random_effects_mean"] = float(mu_re)
    out["D1b"]["random_effects_se"] = float(np.sqrt(1 / wr.sum()))
    out["D1b"]["sd_slopes"] = float(S.std(ddof=1))
    out["D1b"]["median_se_per_gal"] = float(np.median(SE))

    # --- morphology vs SBeff on the two estimators
    y_out, y_med, xs, Ts = [], [], [], []
    for r in rows:
        g = r["name"]
        y, R = r["yN"], r["R"]
        nu = (1 + np.sqrt(1 + 4 / y)) / 2
        y_out.append(np.log10(y * R * nu * (R * nu - 1)))
        P = rotmod(g)
        Rr, Vo, eV, Vg, Vd, Vb, SBd, SBb = P.T
        gbar = (Vg ** 2 + UD * Vd ** 2 + UB * Vb ** 2) * 1e6 / (Rr * KPC)
        gobs = Vo ** 2 * 1e6 / (Rr * KPC)
        a = (gbar / A0) * (gobs / gbar) * (gobs / gbar - 1.0)
        m = (a > 0) & (gbar > 0)
        y_med.append(np.median(np.log10(a[m])))
        xs.append(np.log10(mst[g]["SBeff"])); Ts.append(mst[g]["T"])
    y_out = np.array(y_out); y_med = np.array(y_med); xs = np.array(xs); Ts = np.array(Ts)
    o = {}
    for lab, yy in (("outer", y_out), ("median", y_med)):
        b1, e1, r2_1 = ols(xs, yy)
        b2, e2, r2_2 = ols(Ts, yy)
        X = np.column_stack([np.ones(len(yy)), xs, Ts])
        bb = np.linalg.lstsq(X, yy, rcond=None)[0]
        rr = yy - X @ bb
        s2 = rr @ rr / (len(yy) - 3)
        cov = np.linalg.inv(X.T @ X) * s2
        o[lab] = dict(n=len(yy), sbeff_alone=(b1, e1, r2_1), T_alone=(b2, e2, r2_2),
                      joint_sbeff=(float(bb[1]), float(np.sqrt(cov[1, 1]))),
                      joint_T=(float(bb[2]), float(np.sqrt(cov[2, 2]))))
    o["corr_T_logSBeff"] = float(np.corrcoef(Ts, xs)[0, 1])
    out["morphology"] = o
    json.dump(out, open(os.path.join(HERE, "r6_weighting.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()

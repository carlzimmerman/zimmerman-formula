#!/usr/bin/env python3
"""R7 step 5 — where does the slope live?

(a) sSB is R4's radial gradient divided by the SB-R slope: check sSB = sR/sSBR
    galaxy by galaxy, and give the null's sR next to the observed +0.233/dex.
(b) the per-galaxy slope split by acceleration, gas fraction, morphology,
    inclination, quality, mass — observed vs the constant-a0 null.  If the null
    reproduces the pattern, D1b is geometry; if it reproduces none of it but the
    data have a coherent pattern in a variable the estimator never sees, the
    slope is a property of the data.

Writes r7_structure.json.  Information only; no gate word.
"""
import json
import os

import numpy as np
from scipy import stats

from r7_common import (A0, HERE, KPC, NMIN, SBSIG_MIN, collect, gbar_gobs,
                       load_master, load_rows, rotmod)

NSIM = 150


def per_gal(rows, est="formB", law="real", seed=0, nscale=1.0):
    """sSB, sR, sSBR, n, var, se + covariates per galaxy."""
    mst = load_master()
    rng = np.random.default_rng(seed)
    out = []
    for r in rows:
        g = r["name"]
        P = rotmod(g)
        R = P[:, 0]
        eV = P[:, 2]
        gbar, gobs = gbar_gobs(P)
        y = gobs / gbar
        if law != "real":
            from r7_common import law_gobs
            gt = law_gobs(gbar, law, a0=A0)
            Vt = np.sqrt(gt * R * KPC / 1e6)
            Vobs = Vt + rng.normal(0.0, 1.0, len(Vt)) * eV * nscale
            gobs = Vobs ** 2 * 1e6 / (R * KPC)
            y = gobs / gbar
        a = (gbar / A0) * y * (y - 1.0) if est == "formB" else None
        if a is None:
            a = (gbar / A0) * (y * y - 1.0)
        SB = P[:, 6] + P[:, 7]
        m = (a > 0) & (SB > 0) & (R > 0)
        if m.sum() < NMIN:
            continue
        lx = np.log10(SB[m]); ly = np.log10(a[m]); lr = np.log10(R[m])
        if lx.std(ddof=1) < SBSIG_MIN:
            continue
        def sl(u, v):
            if len(u) < 3 or u.std() == 0:
                return np.nan
            return float(np.polyfit(u, v, 1)[0])
        out.append(dict(
            name=g, sSB=sl(lx, ly), sR=sl(lr, ly), sSBR=sl(lr, lx), n=int(m.sum()),
            gbar_u=float(np.median(gbar[m] / A0)), logMb=float(np.log10(r["Mb_tot"])),
            fg=float(r.get("fg", np.nan)), T=float(mst.get(g, {}).get("T", np.nan)),
            Inc=float(mst.get(g, {}).get("Inc", np.nan)),
            Q=float(mst.get(g, {}).get("Q", np.nan)),
            SBeff=float(mst.get(g, {}).get("SBeff", np.nan)),
            logD=float(np.log10(mst.get(g, {}).get("D", np.nan)) if mst.get(g, {}).get("D", 0) > 0 else np.nan),
            rmax=float(np.log10(R[m].max() / mst[g]["Reff"])) if mst.get(g, {}).get("Reff", 0) > 0 else np.nan,
        ))
    return out


def bin_table(pg, key, edges, labels):
    v = np.array([p[key] for p in pg], float)
    s = np.array([p["sSB"] for p in pg], float)
    o = {}
    for i, lab in enumerate(labels):
        m = (v >= edges[i]) & (v < edges[i + 1])
        if m.sum() == 0:
            continue
        o[lab] = dict(n=int(m.sum()), mean=float(s[m].mean()),
                      se=float(s[m].std(ddof=1) / np.sqrt(m.sum())) if m.sum() > 1 else np.nan)
    return o


def main():
    rows = load_rows()
    out = {}
    real = per_gal(rows, law="real")
    out["n_gal"] = len(real)

    # ---------- (a) sSB is sR / sSBR --------------------------------------
    sSB = np.array([p["sSB"] for p in real])
    sR = np.array([p["sR"] for p in real])
    sSBR = np.array([p["sSBR"] for p in real])
    pred = sR / sSBR
    ok = np.isfinite(pred)
    out["sSB_vs_sR"] = dict(
        n=int(ok.sum()), corr=float(np.corrcoef(sSB[ok], pred[ok])[0, 1]),
        mean_sSB=float(sSB.mean()), mean_sR=float(sR.mean()),
        mean_sSBR=float(sSBR.mean()),
        mean_ratio=float(np.mean(sSB[ok] / pred[ok])),
        implied_sR_from_mean_sSB=float(sSB.mean() * sSBR.mean()),
        ols=[float(x) for x in np.polyfit(pred[ok], sSB[ok], 1)],
    )
    # null sR and sSB
    ns = []
    for i in range(NSIM):
        ns.append(per_gal(rows, law="a0line", seed=400 + i, nscale=2.0))
    sR_n = np.mean([np.mean([p["sR"] for p in d]) for d in ns])
    sSB_n = np.mean([np.mean([p["sSB"] for p in d]) for d in ns])
    sSBR_n = np.mean([np.mean([p["sSBR"] for p in d]) for d in ns])
    out["sSB_vs_sR"]["null_a0line_k2"] = dict(
        sR=float(sR_n), sSB=float(sSB_n), sSBR=float(sSBR_n),
        sd_sR=float(np.std([np.mean([p["sR"] for p in d]) for d in ns], ddof=1)),
        sd_sSB=float(np.std([np.mean([p["sSB"] for p in d]) for d in ns], ddof=1)))

    # ---------- (b) covariates -------------------------------------------
    out["bins_real"] = dict(
        gbar_u=bin_table(real, "gbar_u", (0, 0.3, 1.0, 3.0, 1e9),
                         ("<0.3", "0.3-1", "1-3", ">3")),
        logMb=bin_table(real, "logMb", (0, 8.0, 8.8, 9.6, 1e9),
                        ("<8.0", "8.0-8.8", "8.8-9.6", ">9.6")),
        fg=bin_table(real, "fg", (0, 0.3, 0.5, 0.7, 1.01), ("<0.3", "0.3-0.5", "0.5-0.7", ">0.7")),
        T=bin_table(real, "T", (0, 3.5, 6.5, 8.5, 11.1), ("T<=3", "4-6", "7-8", "9-10")),
        Inc=bin_table(real, "Inc", (0, 45, 60, 75, 91), ("<45", "45-60", "60-75", ">75")),
        logD=bin_table(real, "logD", (-9, 0.7, 1.0, 1.3, 9), ("D<5Mpc", "5-10", "10-20", ">20")),
        rmax=bin_table(real, "rmax", (-9, 0.3, 0.6, 1.0, 9), ("<0.3", "0.3-0.6", "0.6-1.0", ">1.0")),
        Q=bin_table(real, "Q", (0, 1.5, 2.5, 3.5), ("Q1", "Q2", "Q3")),
    )
    # null versions of the same bins
    out["bins_null_a0line_k2"] = {}
    for key, edges, labels in (
            ("gbar_u", (0, 0.3, 1.0, 3.0, 1e9), ("<0.3", "0.3-1", "1-3", ">3")),
            ("logMb", (0, 8.0, 8.8, 9.6, 1e9), ("<8.0", "8.0-8.8", "8.8-9.6", ">9.6")),
            ("fg", (0, 0.3, 0.5, 0.7, 1.01), ("<0.3", "0.3-0.5", "0.5-0.7", ">0.7")),
            ("T", (0, 3.5, 6.5, 8.5, 11.1), ("T<=3", "4-6", "7-8", "9-10")),
            ("Inc", (0, 45, 60, 75, 91), ("<45", "45-60", "60-75", ">75"))):
        acc = {}
        for d in ns:
            for lab, v in bin_table(d, key, edges, labels).items():
                acc.setdefault(lab, []).append(v["mean"])
        out["bins_null_a0line_k2"][key] = {lab: dict(mean=float(np.mean(v)),
                                                     sd=float(np.std(v, ddof=1)))
                                           for lab, v in acc.items()}

    # ---------- (c) partial correlations on the real slopes ---------------
    v = {k: np.array([p[k] for p in real], float)
         for k in ("sSB", "gbar_u", "logMb", "fg", "T", "Inc", "logD", "rmax", "SBeff")}
    out["corr_sSB"] = {}
    for k in ("gbar_u", "logMb", "fg", "T", "Inc", "logD", "rmax", "SBeff"):
        m = np.isfinite(v[k]) & np.isfinite(v["sSB"])
        out["corr_sSB"][k] = dict(n=int(m.sum()),
                                  r=float(np.corrcoef(v[k][m], v["sSB"][m])[0, 1]),
                                  p=float(stats.pearsonr(v[k][m], v["sSB"][m])[1]))
    # multiple regression of sSB on the main axes
    cols = ("gbar_u", "logMb", "fg", "Inc")
    m = np.all([np.isfinite(v[c]) for c in cols] + [np.isfinite(v["sSB"])], axis=0)
    X = np.column_stack([np.ones(m.sum())] + [v[c][m] for c in cols])
    bb = np.linalg.lstsq(X, v["sSB"][m], rcond=None)[0]
    rr = v["sSB"][m] - X @ bb
    cov = np.linalg.inv(X.T @ X) * (rr @ rr / (m.sum() - X.shape[1]))
    out["multi_reg_sSB"] = dict(n=int(m.sum()),
                                terms={c: [float(bb[i + 1]), float(np.sqrt(cov[i + 1, i + 1]))]
                                       for i, c in enumerate(cols)},
                                r2=float(1 - (rr @ rr) / np.sum((v["sSB"][m] - v["sSB"][m].mean()) ** 2)))

    json.dump(out, open(os.path.join(HERE, "r7_structure.json"), "w"), indent=1, default=float)
    print(json.dumps(out, indent=1, default=float)[:6000])


if __name__ == "__main__":
    main()

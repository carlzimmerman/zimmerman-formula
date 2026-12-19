#!/usr/bin/env python3
"""R3 — point-level robustness: recompute a0_eff at every SPARC rotmod radius (form-B inversion
on each point), then per galaxy take the mean/median, and regress on SBeff.

Checks whether the SBeff slope depends on the record's outermost-point estimator.
Information only; no gate word; footings never pooled.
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
MRT = os.path.join(SP, "SPARC_Lelli2016c.mrt")
DATA = os.path.join(ROOT, "qwen_4_push/AGENTS_2026_12_12/QW11_MONKEY_REPIN/pinned/data_v3.json")
A0 = 9.360324825027975e-11
KPC = 3.0856775814913673e19
UD, UB = 0.5, 0.7


def parse_master():
    out = {}
    for l in open(MRT):
        f = l.split()
        if len(f) < 19:
            continue
        try:
            out[f[0]] = dict(T=float(f[1]), Inc=float(f[5]), SBeff=float(f[10]), Q=int(f[17]))
        except Exception:
            continue
    return out


def read_points(g):
    fn = os.path.join(SP, "rotmod", f"{g}_rotmod.dat")
    if not os.path.exists(fn):
        return None
    a = []
    for line in open(fn):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        if len(f) < 8:
            continue
        R, Vo, eV, Vg, Vd, Vb, SBd, SBb = (float(x) for x in f[:8])
        a.append((R, Vo, Vg, Vd, Vb, SBd, SBb))
    return np.array(a)


def ols(x, y):
    n = len(x)
    X = np.column_stack([np.ones(n), x])
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    r = y - X @ b
    s2 = r @ r / (n - 2)
    se = np.sqrt(np.linalg.inv(X.T @ X)[1, 1] * s2)
    return float(b[1]), float(se)


def main():
    mst = parse_master()
    gal = sorted(k for k, v in mst.items() if v["Q"] != 3 and v["Inc"] >= 30)
    dv = json.load(open(DATA))
    rec = {}
    for r in dv["canonical"]:
        if r["set"] == "SPARC":
            rec[r["name"]] = r
    out = {}
    rows = []
    npts = 0
    for g in gal:
        P = read_points(g)
        if P is None or len(P) < 2:
            continue
        R, Vo, Vg, Vd, Vb = P[:, 0], P[:, 1], P[:, 2], P[:, 3], P[:, 4]
        ok = R > 0
        Vbar2 = (Vg ** 2 + UD * Vd ** 2 + UB * Vb ** 2)
        gbar = Vbar2 * 1e6 / (R * KPC)
        gobs = Vo ** 2 * 1e6 / (R * KPC)
        y = gbar / A0
        x = gobs / gbar
        a = y * x * (x - 1.0)         # a0_eff/a0
        good = ok & (a > 0) & (gbar > 0)
        if good.sum() < 2:
            continue
        npts += int(good.sum())
        la = np.log10(a[good])
        rows.append(dict(name=g, n=int(good.sum()), la_med=float(np.median(la)),
                         la_mean=float(np.mean(la)), la_sd=float(np.std(la, ddof=1)),
                         la_outer=float(np.log10(rec[g]["yN"] * rec[g]["R"] *
                                                 ((1 + np.sqrt(1 + 4 / rec[g]["yN"])) / 2) *
                                                 (rec[g]["R"] * ((1 + np.sqrt(1 + 4 / rec[g]["yN"])) / 2) - 1)))
                         if g in rec else np.nan,
                         SBeff=mst[g]["SBeff"], T=mst[g]["T"], fD=None))
    out["n_gal"] = len(rows)
    out["n_pts"] = npts
    xs = np.log10(np.array([r["SBeff"] for r in rows]))
    for key in ("la_med", "la_mean", "la_outer"):
        v = np.array([r[key] for r in rows])
        ok = np.isfinite(v)
        s, se = ols(xs[ok], v[ok])
        rho, prho = stats.spearmanr(xs[ok], v[ok])
        out[key] = dict(n=int(ok.sum()), slope=s, se=se, spearman=float(rho), p=float(prho))
    # agreement of median with outer estimator
    vm = np.array([r["la_med"] for r in rows]); vo = np.array([r["la_outer"] for r in rows])
    ok = np.isfinite(vo)
    out["med_vs_outer"] = dict(mean_diff=float(np.mean(vm[ok] - vo[ok])),
                               sd_diff=float(np.std(vm[ok] - vo[ok], ddof=1)),
                               corr=float(np.corrcoef(vm[ok], vo[ok])[0, 1]))
    # within-galaxy radial slope (fixed effect): log a0eff vs log R
    wit = []
    for g in gal:
        P = read_points(g)
        if P is None or len(P) < 3:
            continue
        R, Vo, Vg, Vd, Vb = P[:, 0], P[:, 1], P[:, 2], P[:, 3], P[:, 4]
        ok = R > 0
        Vbar2 = (Vg ** 2 + UD * Vd ** 2 + UB * Vb ** 2)
        gbar = Vbar2 * 1e6 / (R * KPC); gobs = Vo ** 2 * 1e6 / (R * KPC)
        y = gbar / A0; x = gobs / gbar
        a = y * x * (x - 1.0)
        good = ok & (a > 0) & (gbar > 0)
        if good.sum() < 3:
            continue
        lr = np.log10(R[good]); la = np.log10(a[good])
        r = la - np.mean(la) - (np.mean((lr - lr.mean()) * (la - la.mean())) / np.var(lr, ddof=1)) * (lr - lr.mean())
        if np.var(lr, ddof=1) > 0:
            b = np.mean((lr - lr.mean()) * (la - la.mean())) / np.var(lr, ddof=1)
            wit.append(b)
    wit = np.array(wit)
    out["within_radial_slope"] = dict(n=int(len(wit)), mean=float(np.mean(wit)),
                                      se=float(np.std(wit, ddof=1) / np.sqrt(len(wit))))
    # pooled within-galaxy demeaned slope vs log SBeff is a fixed-effect check (needs SBeff per galaxy)
    json.dump(out, open(os.path.join(HERE, "r3_pointwise.json"), "w"), indent=1)
    for k in ("la_med", "la_mean", "la_outer"):
        print(k, out[k])
    print("med_vs_outer", out["med_vs_outer"])
    print("within_radial_slope", out["within_radial_slope"])
    print("n_gal", out["n_gal"], "n_pts", out["n_pts"])


if __name__ == "__main__":
    main()

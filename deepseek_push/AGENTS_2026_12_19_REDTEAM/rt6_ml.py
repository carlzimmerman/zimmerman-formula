#!/usr/bin/env python3
"""RT6 - the dominant undisclosed systematic: the assumed stellar M/L.

The record's a0_eff needs a baryonic model; the 153 rows use Ud=0.5, Ub=0.7 (a convention,
not a measurement).  This script:
  1. sweeps Ud globally (with Ub = 1.4 Ud, QX8's UPS parameterisation) and Ub alone;
  2. applies a per-galaxy disk M/L that follows an empirical M/L-SBeff relation,
     Ud_i = 0.5 * (SBeff_i / median)^gamma, for gamma = 0.084 (WISE II, P1D), 0.10, 0.13, 0.20;
  3. repeats on the Q==1 high-quality subset (the weakest cut in R1).

Information only; adopts nothing; moves no gate word.
"""
import json
import os
import subprocess

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"],
                      capture_output=True, text=True).stdout.strip()
SP = os.path.join(ROOT, "closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc")
ROT = os.path.join(SP, "rotmod")
MRT = os.path.join(SP, "SPARC_Lelli2016c.mrt")
DATA = os.path.join(ROOT, "qwen_4_push/AGENTS_2026_12_12/QW11_MONKEY_REPIN/pinned/data_v3.json")
A0 = 9.3603e-11              # the constant the pinned rows were built with
KPC_S = 3.0857e19

CHECKS = []


def chk(name, ok, **kw):
    CHECKS.append(dict(name=name, pass_=bool(ok), **kw))
    print(f"{'PASS' if ok else 'FAIL'}  {name}  " + "  ".join(f"{k}={v}" for k, v in kw.items()), flush=True)


def mst_parse():
    out = {}
    for line in open(MRT):
        v = line.split()
        if len(v) < 19:
            continue
        try:
            out[v[0]] = dict(SBeff=float(v[10]), Q=int(v[17]))
        except Exception:
            continue
    return out


def ols(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float)
    n = len(x)
    X = np.column_stack([np.ones(n), x])
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    r = y - X @ b
    s2 = r @ r / (n - 2)
    return float(b[1]), float(np.sqrt(np.linalg.inv(X.T @ X)[1, 1] * s2))


def row_estimator(names, ud_of, ub_of):
    """rebuild the record's outermost-point a0_eff/a0 with a per-galaxy M/L"""
    a = []
    for g in names:
        P = np.loadtxt(os.path.join(ROT, g + "_rotmod.dat"), comments="#", ndmin=2)
        Rk = P[:, 0]
        V2 = np.sign(P[:, 3]) * P[:, 3] ** 2 + ud_of(g) * P[:, 4] ** 2 + ub_of(g) * P[:, 5] ** 2
        Rm = Rk * KPC_S
        gb = V2 * 1e6 / Rm
        go = (P[:, 1] * 1e3) ** 2 / Rm
        m = (Rk > 0) & (gb > 0) & (go > 0) & (P[:, 1] > 0)
        j = int(np.argmax(np.where(m, Rk, -1.0)))
        yy = gb[j] / A0; xx = go[j] / gb[j]
        a.append(yy * xx * (xx - 1.0))
    return np.array(a)


def main():
    mst = mst_parse()
    dv = json.load(open(DATA))
    rows = [r for r in dv["canonical"] if r["set"] == "SPARC"]
    names = [r["name"] for r in rows]
    nu = lambda t: 0.5 + np.sqrt(0.25 + 1.0 / t)
    y = np.array([r["yN"] for r in rows]); R = np.array([r["R"] for r in rows])
    a_ref = y * R * nu(y) * (R * nu(y) - 1.0)
    ys = np.log10(a_ref)
    xs = np.log10(np.array([mst[g]["SBeff"] for g in names]))
    Qf = np.array([mst[g]["Q"] for g in names])
    out = {}

    # sanity: the rebuild with Ud=0.5, Ub=0.7 must equal the rows
    a_re = row_estimator(names, lambda g: 0.5, lambda g: 0.7)
    dev = float(np.max(np.abs(a_re / a_ref - 1)))
    chk("X1_rebuild_matches_rows", dev < 1e-12, max_rel=f"{dev:.2e}")

    # ---------- 1. global sweeps
    gs = {}
    for ud in (0.30, 0.40, 0.50, 0.55, 0.60, 0.70, 0.80, 0.90):
        aa = row_estimator(names, lambda g, u=ud: u, lambda g, u=ud: 1.4 * u)
        ok = aa > 0
        s, se = ols(xs[ok], np.log10(aa[ok]))
        gs[ud] = dict(n=int(ok.sum()), slope=s, se=se)
    out["Ud_sweep"] = gs
    chk("X2_Ud_sweep", True, **{f"Ud{k}": f"{v['slope']:+.4f}" for k, v in gs.items()})
    bs = {}
    for ub in (0.0, 0.35, 0.70, 1.05, 1.40):
        aa = row_estimator(names, lambda g: 0.5, lambda g, u=ub: u)
        ok = aa > 0
        s, se = ols(xs[ok], np.log10(aa[ok]))
        bs[ub] = dict(n=int(ok.sum()), slope=s, se=se)
    out["Ub_sweep"] = bs
    chk("X3_Ub_sweep", True, **{f"Ub{k}": f"{v['slope']:+.4f}" for k, v in bs.items()})

    # ---------- 2. per-galaxy empirical M/L: Ud_i = 0.5 (SBeff/med)^gamma
    med = float(np.median([mst[g]["SBeff"] for g in names]))
    gms = {}
    for gam in (0.0, 0.084, 0.10, 0.13, 0.20):
        f = {g: (mst[g]["SBeff"] / med) ** gam for g in names}
        aa = row_estimator(names, lambda g: 0.5 * f[g], lambda g: 0.7 * f[g])
        ok = aa > 0
        s, se = ols(xs[ok], np.log10(aa[ok]))
        s1, se1 = ols(xs[ok & (Qf == 1)], np.log10(aa[ok & (Qf == 1)]))
        gms[gam] = dict(n=int(ok.sum()), slope=s, se=se, slope_Q1=s1, se_Q1=se1,
                        n_Q1=int((ok & (Qf == 1)).sum()))
        print(f"   gamma={gam:.3f}: all n={ok.sum()} {s:+.4f}+-{se:.4f} | "
              f"Q==1 n={(ok & (Qf == 1)).sum()} {s1:+.4f}+-{se1:.4f}")
    out["gamma_sweep"] = gms
    chk("X4_gamma_WISE", True, gamma0=f"{gms[0.0]['slope']:+.4f}",
        gamma0084=f"{gms[0.084]['slope']:+.4f}", gamma0084_Q1=f"{gms[0.084]['slope_Q1']:+.4f}",
        gamma013=f"{gms[0.13]['slope']:+.4f}", gamma020=f"{gms[0.20]['slope']:+.4f}")

    # ---------- 3. the WISE II per-galaxy M/L itself (not a power law), 101 matched galaxies
    WT = os.path.join(ROOT, "deepseek_push/AGENTS_2026_12_18_P1D_WISE_ML/wise_ii.table1")
    wise = {}
    if os.path.exists(WT):
        for l in open(WT):
            v = l.split()
            if len(v) >= 6:
                try:
                    float(v[1]); float(v[2]); float(v[5])
                except Exception:
                    continue
                wise[v[0]] = float(v[5])
    mnames = [g for g in names if g in wise]
    if len(mnames) > 50:
        med = float(np.median([wise[g] for g in mnames]))
        fx = {g: wise[g] / med for g in mnames}
        res = {}
        for tag, use in (("control", False), ("wise", True)):
            aa = row_estimator(mnames, (lambda g, u=use: 0.5 * (fx[g] if u else 1.0)),
                              (lambda g, u=use: 0.7 * (fx[g] if u else 1.0)))
            ok = aa > 0
            s, se = ols(xs[[names.index(g) for g in mnames]][ok], np.log10(aa[ok]))
            res[tag] = dict(n=int(ok.sum()), slope=s, se=se)
            print(f"   WISE-matched ({len(mnames)}): {tag:8s} n={ok.sum()} {s:+.4f}+-{se:.4f}")
        out["wise_matched"] = res
        chk("X5_wise_matched_rows", True, n=len(mnames),
            control=f"{res['control']['slope']:+.4f}+-{res['control']['se']:.4f}",
            wise=f"{res['wise']['slope']:+.4f}+-{res['wise']['se']:.4f}",
            median_ML=f"{med:.3f}")

    json.dump(out, open(os.path.join(HERE, "rt6_ml.json"), "w"), indent=1)
    npass = sum(c["pass_"] for c in CHECKS)
    print(f"\nRT6 COMPLETE: {npass}/{len(CHECKS)} checks PASS.")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""RT4 - line-by-line verification of every number printed in R1_robustness.md,
plus the R3-vs-R4 CamB add-back, the master SBeff identity, and the A0 provenance of
the pinned rows.

Information only; adopts nothing; moves no gate word.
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
ROT = os.path.join(SP, "rotmod")
DATA = os.path.join(ROOT, "qwen_4_push/AGENTS_2026_12_12/QW11_MONKEY_REPIN/pinned/data_v3.json")
A0 = 9.360324825027975e-11
A0_ROW = 9.3603e-11          # the 5 s.f. constant the rows were actually built with
KPC = 3.0856775814913673e19

CHECKS = []


def chk(name, got, want, tol, fmt=".4f", **kw):
    ok = abs(got - want) <= tol
    CHECKS.append(dict(name=name, pass_=bool(ok), got=float(got), want=float(want)))
    print(f"{'PASS' if ok else 'FAIL'}  {name:44s} got={got:{fmt}} want={want:{fmt}} "
          f"tol={tol:g} " + " ".join(f"{k}={v}" for k, v in kw.items()), flush=True)


def mst_parse():
    out = {}
    for line in open(MRT):
        v = line.split()
        if len(v) < 19:
            continue
        try:
            out[v[0]] = dict(T=int(v[1]), D=float(v[2]), fD=int(v[4]), Inc=float(v[5]),
                             L=float(v[7]), eL=float(v[8]), Reff=float(v[9]), SBeff=float(v[10]),
                             SBdisk=float(v[12]), Q=int(v[17]))
        except Exception:
            continue
    return out


def ols(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float)
    n = len(x)
    X = np.column_stack([np.ones(n), x])
    XtX_inv = np.linalg.inv(X.T @ X)
    b = XtX_inv @ X.T @ y
    r = y - X @ b
    s2 = r @ r / (n - 2)
    se = np.sqrt(np.diag(XtX_inv) * s2)
    return float(b[1]), float(se[1]), float(b[0]), 1 - (r @ r) / np.sum((y - y.mean()) ** 2)


def main():
    mst = mst_parse()
    dv = json.load(open(DATA))
    rows = [r for r in dv["canonical"] if r["set"] == "SPARC"]
    altr = [r for r in dv["alt"] if r["set"] == "SPARC"]
    names = [r["name"] for r in rows]
    n = len(names)
    nu = lambda t: 0.5 + np.sqrt(0.25 + 1.0 / t)
    y = np.array([r["yN"] for r in rows]); R = np.array([r["R"] for r in rows])
    a = y * R * nu(y) * (R * nu(y) - 1.0)
    ys = np.log10(a)
    xs = np.log10(np.array([mst[g]["SBeff"] for g in names]))
    out = {}

    # ---------- provenance of the pinned rows: which a0 built them?
    dy_can = max(abs(r["yN"] * A0 / A0_ROW / (r["yN"] * A0 / A0_ROW) - 1) for r in rows)  # placeholder
    P = np.loadtxt(os.path.join(ROT, names[0] + "_rotmod.dat"), comments="#", ndmin=2)
    # rebuild all yN with the 5 s.f. constant used by MMR1/QX8
    dev = []
    dev_round = []
    for g in names:
        Q = np.loadtxt(os.path.join(ROT, g + "_rotmod.dat"), comments="#", ndmin=2)
        Rm = Q[:, 0] * 3.0857e19
        VB2 = np.sign(Q[:, 3]) * Q[:, 3] ** 2 + 0.5 * Q[:, 4] ** 2 + 0.7 * Q[:, 5] ** 2
        GB = VB2 * 1e6 / Rm
        GO = (Q[:, 1] * 1e3) ** 2 / Rm
        OK = (GB > 0) & (GO > 0) & (Q[:, 1] > 0)
        j = int(np.argmax(np.where(OK, Q[:, 0], -1.0)))
        dev.append(abs(GB[j] / A0 / [r for r in rows if r["name"] == g][0]["yN"] - 1))
        dev_round.append(abs(GB[j] / A0_ROW / [r for r in rows if r["name"] == g][0]["yN"] - 1))
    out["a0_provenance"] = dict(max_dev_full_precision=float(max(dev)),
                                max_dev_row_constant=float(max(dev_round)),
                                ratio=A0 / A0_ROW - 1)
    chk("A0_rows_built_with_9.3603e-11", max(dev_round), 0.0, 3e-12, fmt=".2e")
    print(f"   max relative deviation of yN with canonical a0: {max(dev):.2e} "
          f"(= (a0_can-a0_row)/a0_row = {A0/A0_ROW-1:.2e})")

    # ---------- master SBeff identity
    idn = []
    for g in names:
        m = mst[g]
        s = m["L"] * 1e9 / (2 * np.pi * (m["Reff"] * 1e3) ** 2)
        idn.append(abs(s / m["SBeff"] - 1))
    out["sbeff_identity"] = dict(max_rel=float(max(idn)), median_rel=float(np.median(idn)))
    chk("master_SBeff==L/(2piReff^2)", float(np.median(idn)), 0.0, 2e-3, fmt=".2e")
    print(f"   median |SBeff/(L/2piReff^2)-1| = {np.median(idn):.2e}, max {max(idn):.2e}")

    # ---------- R1 table
    s, se, c, r2 = ols(xs, ys)
    chk("R1 OLS slope", s, 0.1312, 5e-5, fmt=".6f")
    chk("R1 OLS se", se, 0.0345, 5e-5, fmt=".6f")
    chk("R1 r2", r2, 0.087, 5e-4, fmt=".5f")
    rng = np.random.default_rng(1)
    bs = np.array([ols(xs[i], ys[i])[0] for i in (rng.integers(0, n, n) for _ in range(4000))])
    lo, hi = np.percentile(bs, [2.5, 97.5])
    chk("R1 bootstrap low", lo, 0.0598, 2e-3)
    chk("R1 bootstrap high", hi, 0.1961, 2e-3)
    rho, prho = stats.spearmanr(xs, ys)
    chk("R1 spearman rho", rho, 0.294, 1e-3)
    chk("R1 spearman p", prho, 2.2e-4, 1e-5, fmt=".2e")
    tau, ptau = stats.kendalltau(xs, ys)
    chk("R1 kendall tau", tau, 0.203, 1e-3)
    chk("R1 kendall p", ptau, 2.0e-4, 1e-5, fmt=".2e")
    ts = stats.theilslopes(ys, xs)
    chk("R1 theilsen slope", ts.slope, 0.1277, 1e-3)
    chk("R1 theilsen lo", ts.low_slope, 0.0606, 2e-3)
    chk("R1 theilsen hi", ts.high_slope, 0.1947, 2e-3)
    rng = np.random.default_rng(2)
    perm = np.array([ols(rng.permutation(xs), ys)[0] for _ in range(4000)])
    chk("R1 perm p (0 of 4000)", float((np.abs(perm) >= abs(s)).mean()), 0.0, 2.5e-4)
    yw = np.clip(ys, *np.percentile(ys, [5, 95]))
    sw, sew, _, _ = ols(xs, yw)
    chk("R1 winsor5 slope", sw, 0.1069, 5e-4)
    chk("R1 winsor5 se", sew, 0.0283, 5e-4)
    a_old = R ** 2 * (1 + y) - y
    so, seo, _, _ = ols(xs, np.log10(a_old))
    chk("R1 oldline slope", so, 0.1220, 5e-4)
    chk("R1 oldline se", seo, 0.0326, 5e-4)

    # LOO
    loo = np.array([ols(np.delete(xs, i), np.delete(ys, i))[0] for i in range(n)])
    chk("R1 LOO min", loo.min(), 0.1197, 1e-3)
    chk("R1 LOO max", loo.max(), 0.1398, 1e-3)
    print("   LOO most influential:", [(names[i], round(loo[i], 4)) for i in np.argsort(loo)[:4]],
          " max:", [(names[i], round(loo[i], 4)) for i in np.argsort(-loo)[:2]])

    # subsamples
    Qf = np.array([mst[g]["Q"] for g in names])
    fD = np.array([mst[g]["fD"] for g in names])
    T = np.array([mst[g]["T"] for g in names])
    fg = np.array([r["fg"] for r in rows])
    subs = {
        "all": np.ones(n, bool),
        "Q==1": Qf == 1,
        "Q==2": Qf == 2,
        "fD==1": fD == 1,
        "fD==2": fD == 2,
        "no UMa": fD != 4,
        "fg>0.5": fg > 0.5,
        "fg<=0.5": fg <= 0.5,
        "T<=3": T <= 3,
        "T>=7": T >= 7,
        "low half": xs < np.median(xs),
        "high half": xs >= np.median(xs),
        "drop5 low": xs > np.percentile(xs, 5),
        "drop5 high": xs < np.percentile(xs, 95),
    }
    want = {"all": (153, 0.1312, 0.0345), "Q==1": (93, 0.1022, 0.0397), "Q==2": (60, 0.1412, 0.0627),
            "fD==1": (83, 0.1643, 0.0434), "fD==2": (39, 0.1584, 0.0945), "no UMa": (127, 0.1622, 0.0389),
            "fg>0.5": (70, 0.2036, 0.0800), "fg<=0.5": (83, 0.0946, 0.0560), "T<=3": (27, 0.1372, 0.2278),
            "T>=7": (79, 0.3642, 0.1008), "low half": (75, 0.4530, 0.1307),
            "high half": (78, 0.0617, 0.0834), "drop5 low": (145, 0.1186, 0.0366),
            "drop5 high": (145, 0.1255, 0.0378)}
    out["subsamples"] = {}
    for k, mask in subs.items():
        ss, sse, _, _ = ols(xs[mask], ys[mask])
        out["subsamples"][k] = dict(n=int(mask.sum()), slope=float(ss), se=float(sse))
        wn, ws, wse = want[k]
        chk(f"R1 sub {k} n", float(mask.sum()), float(wn), 0.0, fmt=".0f")
        chk(f"R1 sub {k} slope", ss, ws, 5e-4)
        chk(f"R1 sub {k} se", sse, wse, 5e-4)

    # joint with log Mb
    lmb = np.log10(np.array([r["Mb_tot"] for r in rows]))
    X = np.column_stack([np.ones(n), xs, lmb])
    b = np.linalg.lstsq(X, ys, rcond=None)[0]
    rr = ys - X @ b
    s2 = rr @ rr / (n - 3)
    cov = np.linalg.inv(X.T @ X) * s2
    chk("R1 joint b_SBeff", b[1], 0.2302, 5e-4)
    chk("R1 joint se_SBeff", float(np.sqrt(cov[1, 1])), 0.0571, 5e-4)
    chk("R1 joint b_lMb", b[2], -0.0993, 5e-4)
    chk("R1 joint se_lMb", float(np.sqrt(cov[2, 2])), 0.0459, 5e-4)

    # ---------- R3 vs R4: CamB add-back
    def per_gal(minpts):
        per = []
        for g in names:
            Q = np.loadtxt(os.path.join(ROT, g + "_rotmod.dat"), comments="#", ndmin=2)
            Rk = Q[:, 0]
            VB2 = Q[:, 3] ** 2 + 0.5 * Q[:, 4] ** 2 + 0.7 * Q[:, 5] ** 2
            Rm = Rk * KPC
            gb = VB2 * 1e6 / Rm; go = (Q[:, 1] * 1e3) ** 2 / Rm
            m = (Rk > 0) & (gb > 0)
            x = np.where(m, go / np.where(gb > 0, gb, 1), 0)
            aa = np.where(m, (gb / A0) * x * (x - 1.0), -1)
            good = m & (aa > 0)
            if good.sum() < minpts:
                continue
            per.append((g, float(np.median(np.log10(aa[good])))))
        return per

    p3 = per_gal(2); p4 = per_gal(4)
    for lab, pp in (("R3 n>=2 (CamB in)", p3), ("R4 n>=4 (CamB out)", p4)):
        gg = [t[0] for t in pp]
        xx = np.log10(np.array([mst[g]["SBeff"] for g in gg]))
        vv = np.array([t[1] for t in pp])
        ss, sse, _, _ = ols(xx, vv)
        out[lab] = dict(n=len(pp), slope=float(ss), se=float(sse))
        print(f"   {lab}: n={len(pp)} median-SBeff slope {ss:+.4f}+-{sse:.4f}")
    chk("R3 median slope (n>=2, CamB in)", out["R3 n>=2 (CamB in)"]["slope"], 0.1007, 1e-3)
    chk("R4 median slope (n>=4, CamB out)", out["R4 n>=4 (CamB out)"]["slope"], 0.0820, 1e-3)
    chk("CamB add-back = +0.0187", out["R3 n>=2 (CamB in)"]["slope"] - out["R4 n>=4 (CamB out)"]["slope"],
        0.0187, 2e-3)
    chk("CamB SBeff 7.89", mst["CamB"]["SBeff"], 7.89, 5e-3, fmt=".3f")
    cam = [t[1] for t in p3 if t[0] == "CamB"][0]
    chk("CamB la_med -1.503", cam, -1.503, 2e-3, fmt=".4f")

    # ---------- footing rows
    ya = np.array([r["yN"] for r in altr]); Ra = np.array([r["R"] for r in altr])
    aa = ya * Ra * nu(ya) * (Ra * nu(ya) - 1.0)
    out["footing"] = dict(yN_ratio_mean=float(np.mean(ya / y)), yN_ratio_sd=float(np.std(ya / y)),
                          R_ratio_min=float(np.min(Ra / R)), R_ratio_max=float(np.max(Ra / R)),
                          a0eff_ratio_mean=float(np.mean(aa / a)), a0eff_ratio_sd=float(np.std(aa / a)),
                          expected_yN_ratio=A0_ROW / 1.1312e-10)
    chk("footing yN ratio == 9.3603/11.312", out["footing"]["yN_ratio_mean"],
        A0_ROW / 1.1312e-10, 1e-9, fmt=".9f")
    chk("footing a0eff ratio constant", out["footing"]["a0eff_ratio_sd"], 0.0, 1e-12, fmt=".2e")
    print(f"   R_alt/R_can ranges [{out['footing']['R_ratio_min']:.4f}, "
          f"{out['footing']['R_ratio_max']:.4f}]  (rows differ, a0eff does not)")

    json.dump(out, open(os.path.join(HERE, "rt4_memo_table.json"), "w"), indent=1)
    npass = sum(c["pass_"] for c in CHECKS)
    print(f"\nRT4 COMPLETE: {npass}/{len(CHECKS)} checks PASS.")


if __name__ == "__main__":
    main()

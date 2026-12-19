#!/usr/bin/env python3
"""RT1 - independent re-derivation of the SPARC SBeff slope.

Rebuilds yN, R and a0_eff (form B) from the rotmod files by the record's own
construction (QX8 loader text + MMR1 point()), then compares with the pinned
data_v3 rows and recomputes every headline number of R1 from scratch.

Information only; adopts nothing; moves no gate word. Footings never pooled.
Writes rt1_rederive.json, prints per-check lines.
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
A0A = 1.1312035414413022e-10
A0_ROW = 9.3603e-11        # the 5 s.f. constant the pinned rows were actually built with
A0A_ROW = 1.1312e-10
KPC_S = 3.0857e19          # QX8's constant (what built the rows)
KPC = 3.0856775814913673e19
UD, UB, UG = 0.5, 0.7, 1.0  # QX8: UPS=0.5 for disk, 1.4*UPS=0.7 for bulge

CHECKS = []


def chk(name, ok, **kw):
    CHECKS.append(dict(name=name, pass_=bool(ok), **kw))
    print(f"{'PASS' if ok else 'FAIL'}  {name}  " +
          "  ".join(f"{k}={v}" for k, v in kw.items()), flush=True)


def parse_master():
    out = {}
    for line in open(MRT):
        v = line.split()
        if len(v) < 19:
            continue
        try:
            rec = dict(name=v[0], T=int(v[1]), D=float(v[2]), eD=float(v[3]), fD=int(v[4]),
                       Inc=float(v[5]), eInc=float(v[6]), L=float(v[7]), eL=float(v[8]),
                       Reff=float(v[9]), SBeff=float(v[10]), Rdisk=float(v[11]),
                       SBdisk=float(v[12]), MHI=float(v[13]), RHI=float(v[14]),
                       Vflat=float(v[15]), eVflat=float(v[16]), Q=int(v[17]))
            float(rec["SBeff"])
        except Exception:
            continue
        out[v[0]] = rec
    return out


def read_rot(g):
    fn = os.path.join(ROT, f"{g}_rotmod.dat")
    if not os.path.exists(fn):
        return None
    a = []
    for line in open(fn):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        if len(f) < 6:
            continue
        a.append([float(x) for x in f[:8]] if len(f) >= 8 else [float(x) for x in f[:6]] + [0.0, 0.0])
    return np.array(a) if a else None


def nu(y):
    return 0.5 + np.sqrt(0.25 + 1.0 / np.maximum(np.asarray(y, float), 1e-300))


def formb(y, R):
    """the record's form-B inversion, verbatim from R1"""
    return y * R * nu(y) * (R * nu(y) - 1.0)


def ols(x, y, cov="ols"):
    x = np.asarray(x, float); y = np.asarray(y, float)
    n = len(x)
    X = np.column_stack([np.ones(n), x])
    XtX_inv = np.linalg.inv(X.T @ X)
    b = XtX_inv @ X.T @ y
    r = y - X @ b
    s2 = r @ r / (n - 2)
    if cov == "ols":
        se = np.sqrt(np.diag(XtX_inv) * s2)
    else:  # HC3
        XtX_inv = np.linalg.pinv(X.T @ X)
        h = np.einsum("ij,jk,ik->i", X, XtX_inv, X)
        meat = (X * (r / (1 - h))[:, None] ** 2).T @ X
        V = XtX_inv @ meat @ XtX_inv
        se = np.sqrt(np.diag(V))
    r2 = 1 - (r @ r) / np.sum((y - y.mean()) ** 2)
    return dict(slope=float(b[1]), se=float(se[1]), intercept=float(b[0]), r2=float(r2),
                resid=r, r=float(math.sqrt(max(r2, 0.0))))


def main():
    mst = parse_master()
    dv = json.load(open(DATA))
    can = [r for r in dv["canonical"] if r["set"] == "SPARC"]
    alt = [r for r in dv["alt"] if r["set"] == "SPARC"]
    names = [r["name"] for r in can]
    out = dict(n_rows=len(can), n_master=len(mst))

    # ---------- 0. the baseline set is exactly master Q<=2 & Inc>=30 with a rotmod file
    base = sorted(g for g, v in mst.items()
                  if v["Q"] <= 2 and v["Inc"] >= 30.0 and os.path.exists(os.path.join(ROT, g + "_rotmod.dat")))
    chk("A1_baseline_set_153", len(base) == 153 and set(base) == set(names),
        n_base=len(base), n_rows=len(names), only_rows=len(set(names) - set(base)),
        only_base=len(set(base) - set(names)))

    # ---------- 1. rebuild yN, R, a0_eff from rotmod alone (QX8 + MMR1 construction)
    rec = {}
    for g in names:
        P = read_rot(g)
        m = mst[g]
        Rk = P[:, 0]
        Vo, eV, Vg, Vd, Vb = P[:, 1], P[:, 2], P[:, 3], P[:, 4], P[:, 5]
        Rm = Rk * KPC_S                                   # QX8 uses KPC_S
        VB2 = np.sign(Vg) * Vg ** 2 + UD * Vd ** 2 + UB * Vb ** 2
        GB = VB2 * 1e6 / Rm
        GO = (Vo * 1e3) ** 2 / Rm
        OK = (GB > 0) & (GO > 0) & np.isfinite(GB) & (Vo > 0)
        j = int(np.argmax(np.where(OK, Rk, -1.0)))
        gb, go = GB[j], GO[j]
        x = go / gb                                       # geometric gobs/gbar
        y = gb / A0_ROW                                   # the row was built with 9.3603e-11
        R_row = x / float(nu(y))
        a = formb(y, R_row)
        rec[g] = dict(j=j, npts=len(Rk), Rk=float(Rk[j]), gb=gb, go=go, y=y, x=x,
                      R_row=R_row, a=a, a_self=y * x * (x - 1.0),
                      y_can=gb / A0,
                      all_pos=bool(np.all(formb(GB / A0, (GO / GB) / nu(GB / A0))[OK] > 0)),
                      npos=int(np.sum((GO / GB > 1) & OK)), nOK=int(OK.sum()))

    dy = np.array([abs(rec[g]["y"] / r["yN"] - 1) for g, r in zip(names, can)])
    dR = np.array([abs(rec[g]["R_row"] / r["R"] - 1) for g, r in zip(names, can)])
    dyc = np.array([abs(rec[g]["y_can"] / r["yN"] - 1) for g, r in zip(names, can)])
    chk("A2_yN_reproduced_from_rotmod", float(dy.max()) < 1e-12,
        max_rel=float(dy.max()), with_canonical_a0=f"{dyc.max():.2e}")
    chk("A3_R_reproduced_from_rotmod", float(dR.max()) < 1e-12,
        max_rel=float(dR.max()), median_rel=float(np.median(dR)))
    print(f"   provenance: the rows carry yN = gbar/9.3603e-11 (not the full-precision canonical "
          f"a0); using the canonical a0 shifts every yN by {dyc.max():.2e} (constant)")

    # ---------- 2. the estimator is algebraically y*x*(x-1): R*nu(y) == gobs/gbar exactly
    y = np.array([r["yN"] for r in can])
    R = np.array([r["R"] for r in can])
    a = formb(y, R)
    xg = np.array([rec[g]["x"] for g in names])
    lhs = y * R * nu(y) * (R * nu(y) - 1.0)
    rhs = y * xg * (xg - 1.0)
    chk("A4_nu_cancels_exactly", float(np.max(np.abs(lhs / rhs - 1))) < 1e-12,
        max_rel=float(np.max(np.abs(lhs / rhs - 1))),
        note="R = (gobs/gbar)/nu(y) by construction, so R*nu(y)=gobs/gbar")
    chk("A5_a0eff_selfconsistent", float(np.max(np.abs(a / rhs - 1))) < 1e-12,
        max_rel=float(np.max(np.abs(a / rhs - 1))))
    chk("A6_a0eff_positive_all153", bool(np.all(a > 0)), n_pos=int((a > 0).sum()),
        min_a=float(a.min()), min_x=float(xg.min()), argmin_x=names[int(np.argmin(xg))])

    # x distribution: how close to the x=1 boundary (where log a0eff -> -inf)
    o = np.argsort(xg)
    out["x_quantiles"] = {q: float(np.percentile(xg, q)) for q in (0, 1, 2, 5, 10, 25, 50, 75, 100)}
    out["lowest_x"] = [(names[i], float(xg[i]), float(np.log10(a[i]))) for i in o[:8]]
    print("   lowest x:", out["lowest_x"])

    # ---------- 3. headline regression
    xs = np.log10(np.array([mst[g]["SBeff"] for g in names]))
    ys = np.log10(a)
    fit = ols(xs, ys)
    fit3 = ols(xs, ys, cov="hc3")
    rho, prho = stats.spearmanr(xs, ys)
    tau, ptau = stats.kendalltau(xs, ys)
    ts = stats.theilslopes(ys, xs)
    out["ols"] = dict(n=len(xs), slope=fit["slope"], se=fit["se"], se_hc3=fit3["se"],
                      intercept=fit["intercept"], r2=fit["r2"], r=fit["r"],
                      p=float(2 * stats.t.sf(abs(fit["slope"] / fit["se"]), len(xs) - 2)))
    out["spearman"] = dict(rho=float(rho), p=float(prho))
    out["kendall"] = dict(tau=float(tau), p=float(ptau))
    out["theilsen"] = dict(slope=float(ts.slope), lo=float(ts.low_slope), hi=float(ts.high_slope))
    chk("B1_slope_0.1312", abs(fit["slope"] - 0.1312462097060825) < 1e-9, slope=f"{fit['slope']:.6f}")
    chk("B2_se_0.03452", abs(fit["se"] - 0.03452114994195271) < 1e-9, se=f"{fit['se']:.6f}")
    chk("B3_r_0.296", abs(fit["r"] - 0.29557) < 5e-4, r=f"{fit['r']:.4f}", r2=f"{fit['r2']:.5f}")
    chk("B4_spearman_0.294_p2.2e-4", abs(rho - 0.294096) < 1e-5 and abs(prho - 2.2436e-4) < 1e-6,
        rho=f"{rho:.6f}", p=f"{prho:.3e}")
    chk("B5_kendall_0.203", abs(tau - 0.202564) < 1e-5, tau=f"{tau:.6f}", p=f"{ptau:.3e}")
    chk("B6_theilsen_0.1277", abs(ts.slope - 0.127668) < 1e-5, slope=f"{ts.slope:.6f}",
        ci=f"[{ts.low_slope:.4f},{ts.high_slope:.4f}]")
    print(f"   OLS slope {fit['slope']:.6f} +- {fit['se']:.6f} (HC3 {fit3['se']:.6f}), "
          f"r {fit['r']:.4f}, p {out['ols']['p']:.3e}")

    # ---------- 4. bootstrap + LOO (same seed/n as R1)
    rng = np.random.default_rng(1)
    bs = np.array([ols(xs[i], ys[i])["slope"]
                   for i in (rng.integers(0, len(xs), len(xs)) for _ in range(4000))])
    lo, hi = np.percentile(bs, [2.5, 97.5])
    out["boot95"] = [float(lo), float(hi)]
    chk("B7_bootstrap_CI", abs(lo - 0.059816) < 2e-3 and abs(hi - 0.196095) < 2e-3,
        ci=f"[{lo:.4f},{hi:.4f}]")
    loo = np.array([ols(np.delete(xs, i), np.delete(ys, i))["slope"] for i in range(len(xs))])
    out["loo"] = dict(min=float(loo.min()), max=float(loo.max()),
                      top=sorted([(names[i], float(loo[i])) for i in range(len(xs))],
                                 key=lambda t: t[1])[:3])
    chk("B8_loo_range", abs(loo.min() - 0.119683) < 2e-3 and abs(loo.max() - 0.139835) < 2e-3,
        lo=f"{loo.min():.5f}", hi=f"{loo.max():.5f}")

    # ---------- 5. footing comparison
    ya = np.array([r["yN"] for r in alt])
    Ra = np.array([r["R"] for r in alt])
    aa = formb(ya, Ra)
    ratio = aa / a
    chk("C1_alt_over_can_constant", float(np.std(ratio)) < 1e-12,
        mean=float(np.mean(ratio)), sd=float(np.std(ratio)),
        expected=A0_ROW / A0A_ROW, rel_dev=float(abs(np.mean(ratio) / (A0_ROW / A0A_ROW) - 1)))
    chk("C2_a0eff_footing_invariant", float(np.max(np.abs(aa * A0A_ROW / (a * A0_ROW) - 1))) < 1e-12,
        max_rel=float(np.max(np.abs(aa * A0A_ROW / (a * A0_ROW) - 1))))
    fa = ols(xs, np.log10(aa))
    chk("C3_alt_slope_identical", abs(fa["slope"] - fit["slope"]) < 1e-12,
        slope_alt=f"{fa['slope']:.9f}", slope_can=f"{fit['slope']:.9f}")
    dyalt = np.array([abs(r["yN"] * A0A_ROW / (c["yN"] * A0_ROW) - 1) for r, c in zip(alt, can)])
    chk("C4_yN_alt_is_exact_rescale", float(dyalt.max()) < 1e-12, max_rel=float(dyalt.max()))
    # how much the two ROLES differ: yN and R do differ between footings, a0_eff does not
    print(f"   footing: yN_alt/yN_can - 1 = {np.mean(ya/y)-1:+.6f} (sd {np.std(ya/y):.1e}); "
          f"R_alt/R_can in [{np.min(Ra/R):.4f},{np.max(Ra/R):.4f}]; "
          f"a0_eff ratio = {np.mean(aa/a):.9f} (sd {np.std(aa/a):.1e})")

    # ---------- 6. influence: Cook's D and leverage
    n = len(xs)
    X = np.column_stack([np.ones(n), xs])
    XtX_inv = np.linalg.inv(X.T @ X)
    b = XtX_inv @ X.T @ ys
    res = ys - X @ b
    s2 = res @ res / (n - 2)
    h = np.einsum("ij,jk,ik->i", X, XtX_inv, X)
    D = (res ** 2 / (2 * s2)) * h / (1 - h) ** 2
    oD = np.argsort(-D)
    keep = np.ones(n, bool); keep[oD[:5]] = False
    fit5 = ols(xs[keep], ys[keep])
    keep1 = np.ones(n, bool); keep1[oD[:1]] = False
    out["cooks"] = dict(max=float(D.max()), top=[(names[i], float(D[i]), float(xs[i]), float(ys[i]))
                                                for i in oD[:8]],
                        slope_drop5=fit5["slope"], se_drop5=fit5["se"],
                        slope_drop1=ols(xs[keep1], ys[keep1])["slope"])
    chk("D1_cooks_D_max", True, D_max=f"{D.max():.4f}", gal=names[oD[0]],
        slope_drop_top5=f"{fit5['slope']:.4f}+-{fit5['se']:.4f}")
    chk("D2_leverage_none_degenerate", bool(h.max() < 0.5), h_max=f"{h.max():.3f}",
        n_h_gt_0p1=int((h > 0.1).sum()))
    print("   Cook's D top:", [(t[0], round(t[1], 4)) for t in out["cooks"]["top"]])

    # ---------- 7. the two channels of the estimator: log a0eff = log y + log x + log(x-1)
    dec = {}
    for lab, v in (("log_y", np.log10(y)), ("log_x", np.log10(xg)), ("log_xm1", np.log10(xg - 1.0))):
        f = ols(xs, v)
        dec[lab] = dict(slope=f["slope"], se=f["se"])
    dec["sum"] = dec["log_y"]["slope"] + dec["log_x"]["slope"] + dec["log_xm1"]["slope"]
    out["channel_decomposition"] = dec
    chk("E1_channel_sum_equals_slope", abs(dec["sum"] - fit["slope"]) < 1e-9,
        **{k: round(v["slope"], 4) for k, v in dec.items() if k != "sum"})

    # ---------- 8. distance: a0_eff is exactly proportional to 1/D
    D = np.array([mst[g]["D"] for g in names])
    lD = np.log10(D)
    sD = np.log10(np.array([mst[g]["SBeff"] for g in names]))
    # a0_eff*D should be distance-free: compare the rank/spread of log a0eff + log D
    rd = float(np.corrcoef(lD, sD)[0, 1])
    rd_a = float(np.corrcoef(lD, ys)[0, 1])
    Xd = np.column_stack([np.ones(n), xs, lD])
    bd = np.linalg.lstsq(Xd, ys, rcond=None)[0]
    rd3 = ys - Xd @ bd
    s2d = rd3 @ rd3 / (n - 3)
    covd = np.linalg.inv(Xd.T @ Xd) * s2d
    out["distance"] = dict(corr_logD_logSBeff=rd, corr_logD_loga0eff=rd_a,
                           slope_controlling_logD=float(bd[1]), se=float(np.sqrt(covd[1, 1])),
                           slope_logD=float(bd[2]), se_logD=float(np.sqrt(covd[2, 2])))
    chk("F1_distance_controlled_slope", True, r_logD_SBeff=f"{rd:+.3f}",
        slope=f"{bd[1]:.4f}+-{np.sqrt(covd[1,1]):.4f}", slope_logD=f"{bd[2]:.4f}+-{np.sqrt(covd[2,2]):.4f}")

    # ---------- 9. regressor/regressand independence: is SBeff sharing photometry with y?
    # y = gbar/a0 with gbar = Vbar^2/r; Vdisk^2 ~ Upsilon * Sigma_disk * r  (same photometry as SBeff)
    fg = np.array([r["fg"] for r in can])
    xy = ols(xs, np.log10(y))
    out["y_on_sbeff"] = dict(slope=xy["slope"], se=xy["se"])
    # gas-only a0_eff: no stellar photometry in the estimator at all
    agas = []
    for g, r in zip(names, can):
        P = read_rot(g)
        Rm = P[:, 0] * KPC_S
        Vg = P[:, 3]
        GBg = (np.sign(Vg) * Vg ** 2) * 1e6 / Rm
        GO = (P[:, 1] * 1e3) ** 2 / Rm
        OK = (GBg > 0) & (GO > 0) & (P[:, 1] > 0)
        j = int(np.argmax(np.where(OK, P[:, 0], -1.0)))
        yg = GBg[j] / A0
        xgg = GO[j] / GBg[j]
        agas.append(yg * xgg * (xgg - 1.0))
    agas = np.array(agas)
    okg = agas > 0
    fgfit = ols(xs[okg], np.log10(agas[okg]))
    out["gas_only_estimator"] = dict(n=int(okg.sum()), slope=fgfit["slope"], se=fgfit["se"])
    chk("G1_gas_only_estimator", True, n=int(okg.sum()),
        slope=f"{fgfit['slope']:.4f}+-{fgfit['se']:.4f}")

    json.dump(out, open(os.path.join(HERE, "rt1_rederive.json"), "w"), indent=1)
    npass = sum(c["pass_"] for c in CHECKS)
    print(f"\nRT1 COMPLETE: {npass}/{len(CHECKS)} checks PASS.")


if __name__ == "__main__":
    main()

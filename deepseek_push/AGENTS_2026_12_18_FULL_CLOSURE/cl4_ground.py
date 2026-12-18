#!/usr/bin/env python3
"""CL4 ground: reproduce the record's form-B implied-a0 rows (SB4 addendum numbers) from the
pinned data, so every CL4 statement about the data is computed here and not quoted blind."""
import json, os, subprocess
import numpy as np

ROOT = subprocess.run(["git", "-C", os.path.dirname(os.path.abspath(__file__)), "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
SP = os.path.join(ROOT, "closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc")
MST = os.path.join(SP, "SPARC_Lelli2016c.mrt")
DATA = os.path.join(ROOT, "qwen_4_push/AGENTS_2026_12_12/QW11_MONKEY_REPIN/pinned/data_v3.json")

A0 = dict(canonical=9.360324825e-11, alt=1.131203541e-10)


def parse_master():
    out = {}
    for l in open(MST):
        v = l.split()
        if len(v) < 19:
            continue
        try:
            out[v[0]] = dict(T=int(v[1]), SBeff=float(v[10]), Q=int(v[17]),
                             MHI=float(v[13]), L=float(v[7]), D=float(v[2]),
                             Inc=float(v[5]), Vflat=float(v[15]), Reff=float(v[9]))
        except Exception:
            continue
    return out


def rows(footing):
    d = json.load(open(DATA))[footing]
    m = parse_master()
    keep, miss = [], 0
    for r in d:
        if r.get("set") != "SPARC":
            continue
        nm = r["name"]
        if nm not in m:
            miss += 1
            continue
        mm = m[nm]
        R = r["R"]; yN = r["yN"]
        # form-B inversion (SB4 addendum): a0_eff/a0 = R^2 + R(R-1) g_B/a0,
        # g_B/a0 = y*nu(y)  with nu = (1+sqrt(1+4/y))/2.  NB: yN = g_N/a0 is NOT g_B/a0;
        # using yN here is the naive reading of the addendum's first form and gives +0.1179
        # instead of the record's +0.1312 (10% low).
        nu = (1.0 + np.sqrt(1.0 + 4.0 / yN)) / 2.0
        ratio = R * R + R * (R - 1.0) * yN * nu
        keep.append(dict(name=nm, R=R, yN=yN, fg=r["fg"], lMb=np.log10(r["Mb_tot"]),
                         ratio_yN=R * R + R * (R - 1.0) * yN,
                         lSBeff=np.log10(mm["SBeff"]), T=mm["T"], SBeff=mm["SBeff"],
                         ratio=ratio, la=np.log10(ratio) if ratio > 0 else np.nan))
    return keep, miss


def ols(y, Xs, names):
    A = np.column_stack([np.ones_like(y)] + Xs)
    beta, *_ = np.linalg.lstsq(A, y, rcond=None)
    dof = len(y) - A.shape[1]
    resid = y - A @ beta
    s2 = resid @ resid / dof
    cov = s2 * np.linalg.inv(A.T @ A)
    se = np.sqrt(np.diag(cov))
    return beta, se, np.std(resid, ddof=A.shape[1])


for foot in ("canonical", "alt"):
    r, miss = rows(foot)
    y = np.array([x["la"] for x in r])
    lS = np.array([x["lSBeff"] for x in r])
    T = np.array([x["T"] for x in r])
    fg = np.array([x["fg"] for x in r])
    lM = np.array([x["lMb"] for x in r])
    ratio = np.array([x["ratio"] for x in r])
    ok = np.isfinite(y) & np.isfinite(fg) & (ratio > 0)
    print(f"== {foot}: SPARC rows {len(r)} (master-miss {miss}); finite {ok.sum()}")
    print(f"   median a0_eff/a0 {np.median(ratio[ok]):.3f}  scatter {y[ok].std(ddof=1):.3f} dex")
    for lab, v in (("lSBeff", lS), ("T", T), ("fg", fg), ("lMb", lM)):
        b, se, sd = ols(y[ok], [v[ok]], [lab])
        print(f"   slope vs {lab:7s} {b[1]:+.4f} +- {se[1]:.4f}   z {b[1]/se[1]:+.1f}   sdres {sd:.3f}")
    b, se, sd = ols(y[ok], [lS[ok], lM[ok]], ["lS", "lM"])
    print(f"   joint lSBeff {b[1]:+.4f} +- {se[1]:.4f} (z {b[1]/se[1]:+.1f}); lMb {b[2]:+.4f} +- {se[2]:.4f} (z {b[2]/se[2]:+.1f}); sdres {sd:.3f}")
    q = np.quantile(lS[ok], [0, .25, .5, .75, 1.0])
    idx = np.digitize(lS[ok], q[1:4])
    print("   SBeff-quartile mean a0_eff/a0: " + " / ".join(
        f"{ratio[ok][idx == k].mean():.3f}" for k in range(4)))
    print("   quartile log10 SBeff means:    " + " / ".join(
        f"{lS[ok][idx == k].mean():.2f}" for k in range(4)))
    print("   quartile n: " + " / ".join(str(int((idx == k).sum())) for k in range(4)))
    b, se, sd = ols(y[ok], [lS[ok] - lS[ok].mean()], ["dS"])
    print(f"   intercept at mean lSBeff: {10**b[0]:.3f} a0  (log {b[0]:+.4f} +- {se[0]:.4f})")
    print(f"   sd(log10 SBeff) {lS[ok].std(ddof=1):.3f} dex")
    # per-quartile standard error of the mean
    for k in range(4):
        v = ratio[ok][idx == k]
        lv = np.log10(v)
        print(f"     Q{k+1}: mean {np.log10(v.mean()):+.3f} dex  se {lv.std(ddof=1)/np.sqrt(len(v)):.3f} dex  n {len(v)}")

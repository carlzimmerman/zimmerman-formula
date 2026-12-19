#!/usr/bin/env python3
"""r8lib — carrier-question library for R8.

Two estimators, one table, 153 SPARC galaxies:

  record (outermost point)   la_rec = log10( y*R*nu*(R*nu-1) ),  y = yN,  R = pinned row R,
                             nu = (1+sqrt(1+4/y))/2.  Identically log10 a0_eff/a0 with
                             a0_eff = gobs(gobs-gbar)/gbar at the pinned point.
  median over rotmod radii   la_med = median over the a0_eff>0 rotmod points of
                             log10 a0_eff, with gbar = (Vgas^2 + Ud*Vdisk^2 + Ub*Vbul^2)*1e6/(R*KPC)

The estimator is a0-free, so every data number is common to both footings; footings are
never pooled.  Information only; adopts nothing; moves no gate word.

Loading/estimator code is imported from R5's r5lib (read-only) so the numbers are the
same pipeline that produced +0.1312 and +0.1007.
"""
import json
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"],
                      capture_output=True, text=True).stdout.strip()
R5DIR = os.path.join(ROOT, "deepseek_push", "AGENTS_2026_12_19_R5_RADIAL_CONFOUND")
sys.path.insert(0, R5DIR)
try:
    import r5lib as R5  # noqa: E402
except Exception as exc:  # pragma: no cover
    raise SystemExit("r8lib needs R5's r5lib.py (%s)" % exc)

# re-export the pieces of the R5 pipeline this lane needs (same code path, no copy)
load_baseline = R5.load_baseline
read_points = R5.read_points
gbars = R5.gbars
gobss = R5.gobss
a0eff = R5.a0eff
gal_stats = R5.gal_stats
synthetic_rows = R5.synthetic_rows
fixed_r_slope = R5.fixed_r_slope

A0 = R5.A0
A0_ALT = R5.A0_ALT
KPC = R5.KPC
UD, UB = R5.UD, R5.UB
SP = R5.SP
MRT = R5.MRT
DATA = R5.DATA

# ---------------------------------------------------------------------------
# predictors: name -> (label, transform)
# ---------------------------------------------------------------------------
PREDICTORS = {
    # label, log10 transform of the master/row quantity (None = linear)
    "T":        ("T (morphological type)", None),
    "logSBeff": ("log10 SBeff [L/pc^2]", "SBeff"),
    "logSBdisk": ("log10 SBdisk (disk central SB)", "SBdisk"),
    "logMb":    ("log10 M_b,tot [Msun]", "Mb"),
    "logReff":  ("log10 Reff [kpc]", "Reff"),
    "logRdisk": ("log10 Rdisk [kpc]", "Rdisk"),
    "logVflat": ("log10 Vflat [km/s]", "Vflat"),
    "fg":       ("f_gas (row)", None),
    "logMHI":   ("log10 M_HI [Msun]", "MHI"),
    "logRHI":   ("log10 R_HI [kpc]", "RHI"),
    "logD":     ("log10 D [Mpc]", "D"),
    "logL36":   ("log10 L_3.6 [1e9 Lsun]", "L36"),
    "logMHIoL": ("log10 M_HI/L_3.6", None),
    "logReffRd": ("log10 Reff/Rdisk", None),
    "logrouter": ("log10 R_outer(rotmod) [kpc]", None),
    "logrmed":  ("log10 R_med(rotmod) [kpc]", None),
    "Inc":      ("inclination [deg]", None),
    "Q":        ("quality flag Q", None),
    "logVobs":  ("log10 V_obs(outer) [km/s]", None),
    "loggbar":  ("log10 g_bar(outer)", None),
}

# predictors whose log affects nothing physical if <=0 (skip if non-positive)
LOG_SOURCES = ["SBeff", "SBdisk", "Mb", "Reff", "Rdisk", "Vflat", "MHI", "RHI", "D", "L36"]


def build_table(nmin=2, ud=UD, ub=UB, verbose=False):
    """One row per galaxy; both estimators + every candidate predictor."""
    mst, rec, names = R5.load_baseline()
    rows = []
    for g in names:
        P = R5.read_points(g)
        if P is None:
            continue
        R, Vo, eV, Vg, Vd, Vb, SBd, SBb = P.T
        st = R5.gal_stats(R, Vo, eV, Vg, Vd, Vb, SBd, SBb, ud, ub, nmin)
        if st["n"] < nmin:
            continue
        r = dict(name=g, n=st["n"], n_all=st["n_all"], la_med=st["la_med"],
                 la_mean=st["la_mean"], la_outer_rot=st["la_outer"],
                 rmed=st["rmed"], router=float(R.max()), rmin=st["rmin"],
                 rmax=st["rmax"], sR=st["sR"], seR=st["seR"], la_sd=st["la_sd"],
                 npts_r=int(len(R)))
        m = mst[g]
        for k in ["T", "D", "Inc", "L36", "Reff", "SBeff", "Rdisk", "SBdisk",
                  "MHI", "RHI", "Vflat", "Q"]:
            r[k] = m[k]
        r["e_D"] = m["e_D"]
        r["f_D"] = m["f_D"]
        q = rec[g]
        r.update(yN=q["yN"], Rpinned=q["R"], Mb=q["Mb_tot"], Sigma_b=q["Sigma_b"],
                 fg=q["fg"], V_b=q["V_b"], fg_row=q["fg"])
        # record estimator, exactly as the pinned row defines it
        y = q["yN"]
        nu = 0.5 * (1.0 + np.sqrt(1.0 + 4.0 / y))
        x = q["R"] * nu
        r["la_rec"] = float(np.log10(y * x * (x - 1.0)))
        r["x_rec"] = float(x)
        r["loggbar"] = float(np.log10(y * A0))
        rows.append(r)
    # derived predictors
    for r in rows:
        r["logSBeff"] = safe_log(r["SBeff"])
        r["logSBdisk"] = safe_log(r["SBdisk"])
        r["logMb"] = safe_log(r["Mb"])
        r["logReff"] = safe_log(r["Reff"])
        r["logRdisk"] = safe_log(r["Rdisk"])
        r["logVflat"] = safe_log(r["Vflat"])
        r["logMHI"] = safe_log(r["MHI"])
        r["logRHI"] = safe_log(r["RHI"])
        r["logD"] = safe_log(r["D"])
        r["logL36"] = safe_log(r["L36"])
        r["logMHIoL"] = (np.log10(r["MHI"] / r["L36"])
                         if r["MHI"] > 0 and r["L36"] > 0 else np.nan)
        r["logReffRd"] = (np.log10(r["Reff"] / r["Rdisk"])
                         if r["Reff"] > 0 and r["Rdisk"] > 0 else np.nan)
        r["logrouter"] = float(np.log10(r["router"]))
        r["logrmed"] = float(r["rmed"])            # rmed is already log10(R/kpc)
        # put both estimators in the same units: dex relative to a0 (a constant offset,
        # so no slope anywhere changes; only the intercept/means)
        r["la_med"] = r["la_med"] - np.log10(A0)
        r["la_outer_rot"] = r["la_outer_rot"] - np.log10(A0)
        r["logVobs"] = float(np.log10(np.sqrt(r["x_rec"] * r["yN"] * A0 * r["Rpinned"] * KPC / 1e6)))
    if verbose:
        print("r8lib: %d galaxies (nmin=%d, Ud=%.2f Ub=%.2f)" % (len(rows), nmin, ud, ub))
    return rows


def safe_log(v):
    return float(np.log10(v)) if v is not None and np.isfinite(v) and v > 0 else np.nan


def arr(rows, k):
    return np.array([r[k] for r in rows], float)


# ---------------------------------------------------------------------------
# regression utilities (self-contained; scipy-only for p-values / F tails)
# ---------------------------------------------------------------------------
def ols_full(x, y):
    """simple OLS with slope, se, r, r2, p, n."""
    from scipy import stats
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    m = np.isfinite(x) & np.isfinite(y)
    x, y = x[m], y[m]
    n = len(x)
    if n < 4:
        return dict(n=n, slope=np.nan, se=np.nan, r=np.nan, r2=np.nan, p=np.nan)
    xm, ym = x.mean(), y.mean()
    sxx = ((x - xm) ** 2).sum()
    sxy = ((x - xm) * (y - ym)).sum()
    b = sxy / sxx
    a = ym - b * xm
    res = y - (a + b * x)
    rss = (res ** 2).sum()
    s2 = rss / (n - 2)
    se = np.sqrt(s2 / sxx)
    r = sxy / np.sqrt(sxx * ((y - ym) ** 2).sum())
    t = b / se if se > 0 else np.nan
    p = 2 * stats.t.sf(abs(t), n - 2) if np.isfinite(t) else np.nan
    return dict(n=n, slope=float(b), se=float(se), r=float(r), r2=float(r * r),
                p=float(p), rss=float(rss), intercept=float(a),
                xsd=float(x.std(ddof=1)), ysd=float(y.std(ddof=1)))


def ols_multi(cols, y, names=None):
    """y ~ 1 + cols; returns coefs, ses, r2, rss, aic, bic, vif, n."""
    y = np.asarray(y, float)
    cols = [np.asarray(c, float) for c in cols]
    m = np.isfinite(y)
    for c in cols:
        m &= np.isfinite(c)
    y = y[m]
    cols = [c[m] for c in cols]
    n = len(y)
    X = np.column_stack([np.ones(n)] + cols)
    k = X.shape[1]
    XtX = X.T @ X
    b = np.linalg.solve(XtX, X.T @ y)
    res = y - X @ b
    rss = float(res @ res)
    dof = n - k
    s2 = rss / dof
    cov = np.linalg.inv(XtX) * s2
    se = np.sqrt(np.diag(cov))
    tss = float(((y - y.mean()) ** 2).sum())
    r2 = 1.0 - rss / tss
    # AIC/BIC for the Gaussian model with unknown variance (k + 1 params)
    kk = k + 1
    aic = n * np.log(rss / n) + 2 * kk
    bic = n * np.log(rss / n) + kk * np.log(n)
    # VIF from the correlation matrix of the regressors
    vif = []
    for i, c in enumerate(cols):
        others = [c2 for j, c2 in enumerate(cols) if j != i]
        if not others:
            vif.append(1.0)
            continue
        Xo = np.column_stack([np.ones(n)] + others)
        bo = np.linalg.lstsq(Xo, c, rcond=None)[0]
        ro = c - Xo @ bo
        r2o = 1.0 - (ro @ ro) / ((c - c.mean()) ** 2).sum()
        vif.append(float(1.0 / max(1e-12, 1.0 - r2o)))
    out = dict(n=n, rss=rss, r2=float(r2), aic=float(aic), bic=float(bic), dof=int(dof),
               vif=vif, coefs=[float(v) for v in b], ses=[float(v) for v in se])
    if names:
        out["names"] = names
    return out


def ftest(rss0, rss1, df0, df1):
    """nested F: model1 (larger, rss1) vs model0 (smaller, rss0)."""
    from scipy import stats
    if not np.isfinite(rss0) or not np.isfinite(rss1):
        return dict(F=np.nan, p=np.nan, ddf=0)
    ddf = df0 - df1
    if ddf <= 0 or df1 <= 0:
        return dict(F=np.nan, p=np.nan, ddf=ddf)
    F = ((rss0 - rss1) / ddf) / (rss1 / df1)
    p = float(stats.f.sf(F, ddf, df1))
    return dict(F=float(F), p=p, ddf=int(ddf))


def spearman(x, y):
    from scipy import stats
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    m = np.isfinite(x) & np.isfinite(y)
    rho, p = stats.spearmanr(x[m], y[m])
    return float(rho), float(p)


def boot_slope(x, y, nboot=4000, seed=7):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    m = np.isfinite(x) & np.isfinite(y)
    x, y = x[m], y[m]
    rng = np.random.default_rng(seed)
    n = len(x)
    bs = np.empty(nboot)
    for i in range(nboot):
        k = rng.integers(0, n, n)
        xm, ym = x[k].mean(), y[k].mean()
        sxx = ((x[k] - xm) ** 2).sum()
        bs[i] = ((x[k] - xm) * (y[k] - ym)).sum() / sxx if sxx > 0 else np.nan
    return dict(lo=float(np.nanpercentile(bs, 2.5)), hi=float(np.nanpercentile(bs, 97.5)),
                sd=float(np.nanstd(bs, ddof=1)))


def residualise(y, x):
    """residual of y after removing a linear fit on x (both finite-masked)."""
    y = np.asarray(y, float)
    x = np.asarray(x, float)
    m = np.isfinite(x) & np.isfinite(y)
    out = np.full(len(y), np.nan)
    if m.sum() < 4:
        return out
    X = np.column_stack([np.ones(m.sum()), x[m]])
    b = np.linalg.lstsq(X, y[m], rcond=None)[0]
    out[m] = y[m] - X @ b
    return out


def save(obj, fn):
    p = os.path.join(HERE, fn)
    with open(p, "w") as f:
        json.dump(obj, f, indent=1, default=float)
    print("wrote", p)
    return p


def clean(o):
    """recursively make json-safe"""
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return float(o)
    if isinstance(o, float):
        return None if not np.isfinite(o) else o
    return o


if __name__ == "__main__":
    rows = build_table(verbose=True)
    la = arr(rows, "la_rec")
    lm = arr(rows, "la_med")
    print("la_rec  mean %.4f sd %.4f" % (la.mean(), la.std(ddof=1)))
    print("la_med  mean %.4f sd %.4f" % (np.nanmean(lm), np.nanstd(lm, ddof=1)))
    for p in ["logSBeff", "T"]:
        s1 = ols_full(arr(rows, p), la)
        s2 = ols_full(arr(rows, p), lm)
        print("%-9s rec %+0.4f+-%0.4f r2 %.3f | med %+0.4f+-%0.4f r2 %.3f"
              % (p, s1["slope"], s1["se"], s1["r2"], s2["slope"], s2["se"], s2["r2"]))
    print("corr(T, logSBeff) = %.3f" % np.corrcoef(arr(rows, "T"), arr(rows, "logSBeff"))[0, 1])
    print("max |la_rec - la_outer_rot| = %.2e"
          % np.nanmax(np.abs(la - arr(rows, "la_outer_rot"))))

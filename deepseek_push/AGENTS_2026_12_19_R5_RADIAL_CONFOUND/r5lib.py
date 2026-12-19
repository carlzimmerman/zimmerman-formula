#!/usr/bin/env python3
"""r5lib — shared loading / estimator code for R5 (radial-confound adjudication).

Estimator (form-B), a0-free:
    gbar = (Vgas^2 + Ud*Vdisk^2 + Ub*Vbul^2) * 1e6 / (R_kpc * KPC)
    gobs = Vobs^2 * 1e6 / (R_kpc * KPC)
    a0_eff = gobs * (gobs - gbar) / gbar
which is identical to  a0_eff/a0 = y*R*nu*(R*nu-1),  y=gbar/a0, nu=(1+sqrt(1+4/y))/2.
For the a0-line (gobs^2 - gbar^2 = a0*gbar) the estimator returns exactly a0 at every
point; therefore any measured radial trend of log10 a0_eff is a statement about the
data's departure from that line, not a property of the algebra.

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

A0 = 9.360324825027975e-11          # canonical footing (never pooled with alt)
A0_ALT = 1.1312035414413022e-10
KPC = 3.0856775814913673e19
UD, UB = 0.5, 0.7


def parse_master():
    """SPARC master table, Lelli et al. 2016 (columns as in the MRT)."""
    out = {}
    for l in open(MRT):
        f = l.split()
        if len(f) < 19:
            continue
        try:
            out[f[0]] = dict(T=float(f[1]), D=float(f[2]), e_D=float(f[3]), f_D=float(f[4]),
                             Inc=float(f[5]), e_Inc=float(f[6]), L36=float(f[7]),
                             e_L36=float(f[8]), Reff=float(f[9]), SBeff=float(f[10]),
                             Rdisk=float(f[11]), SBdisk=float(f[12]), MHI=float(f[13]),
                             RHI=float(f[14]), Vflat=float(f[15]), e_Vflat=float(f[16]),
                             Q=int(f[17]))
        except Exception:
            continue
    return out


def read_points(g):
    """rotmod columns: R, Vobs, eV, Vgas, Vdisk, Vbul, SBdisk, SBbul (SB in Lsun/pc^2)."""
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
        a.append([float(x) for x in f[:8]])
    return np.array(a) if a else None


def gbars(R, Vg, Vd, Vb, ud=UD, ub=UB):
    V2 = Vg ** 2 + ud * Vd ** 2 + ub * Vb ** 2
    return V2 * 1e6 / (R * KPC)


def gobss(R, Vo):
    return Vo ** 2 * 1e6 / (R * KPC)


def a0eff(gobs, gbar):
    return gobs * (gobs - gbar) / gbar


def nu_of_y(y):
    return 0.5 * (1.0 + np.sqrt(1.0 + 4.0 / y))


def vobs_from_a0line(gbar, a0):
    """gobs^2 - gbar^2 = a0*gbar  ->  gobs = (gbar + sqrt(gbar^2+4 a0 gbar))/2."""
    gobs = 0.5 * (gbar + np.sqrt(gbar ** 2 + 4.0 * a0 * gbar))
    return gobs


def vobs_from_simple_mu(gbar, a0):
    """simple interpolation: gobs = gbar/(1-exp(-sqrt(gbar/a0)))."""
    y = gbar / a0
    return gbar / (1.0 - np.exp(-np.sqrt(y)))


def ols(x, y, w=None):
    """slope, se of y on x, optional weights (w = 1/sigma^2)."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n = len(x)
    if n < 3:
        return np.nan, np.nan
    X = np.column_stack([np.ones(n), x])
    if w is None:
        b = np.linalg.lstsq(X, y, rcond=None)[0]
        r = y - X @ b
        s2 = r @ r / (n - 2)
        XtX = X.T @ X
    else:
        # sqrt-weight formulation: no n x n matrix, no overflow
        sw = np.sqrt(np.asarray(w, float))
        Xw = X * sw[:, None]
        yw = y * sw
        b = np.linalg.lstsq(Xw, yw, rcond=None)[0]
        r = y - X @ b
        s2 = (np.asarray(w, float) * r * r).sum() / (n - 2)
        XtX = Xw.T @ Xw
    se = np.sqrt(np.linalg.inv(XtX)[1, 1] * s2)
    return float(b[1]), float(se)


def wls_multi(cols, y, w=None):
    """multiple regression y ~ cols (list of arrays); returns coefs, ses, r2."""
    X = np.column_stack([np.ones(len(y))] + [np.asarray(c, float) for c in cols])
    y = np.asarray(y, float)
    if w is None:
        XtX = X.T @ X
    else:
        XtX = X.T @ (np.asarray(w)[:, None] * X)
    Xty = X.T @ y if w is None else X.T @ (np.asarray(w) * y)
    b = np.linalg.solve(XtX, Xty)
    r = y - X @ b
    if w is None:
        s2 = r @ r / (len(y) - X.shape[1])
    else:
        s2 = (np.asarray(w) * r * r).sum() / (len(y) - X.shape[1])
    cov = np.linalg.inv(XtX) * s2
    se = np.sqrt(np.diag(cov))
    ss = 1.0 - (r @ r) / ((y - y.mean()) @ (y - y.mean())) if len(y) > 1 else np.nan
    return b, se, float(ss)


def per_galaxy(R, Vo, Vg, Vd, Vb, ud=UD, ub=UB):
    """All per-point estimator products for one galaxy; returns dict of arrays."""
    gbar = gbars(R, Vg, Vd, Vb, ud, ub)
    gobs = gobss(R, Vo)
    a = a0eff(gobs, gbar)
    return dict(gbar=gbar, gobs=gobs, a=a)


def gal_stats(R, Vo, eV, Vg, Vd, Vb, SBd, SBb, ud=UD, ub=UB, nmin=4):
    """Per-galaxy statistics on the a0_eff>0 points, exactly as R3/R4."""
    ok = (R > 0) & np.isfinite(Vo) & np.isfinite(R)
    d = per_galaxy(R, Vo, Vg, Vd, Vb, ud, ub)
    a, gbar, gobs = d["a"], d["gbar"], d["gobs"]
    m = ok & (a > 0) & (gbar > 0) & np.isfinite(a)
    n = int(m.sum())
    out = dict(n=n, n_all=int(ok.sum()))
    if n < nmin:
        return out
    lr = np.log10(R[m])
    la = np.log10(a[m])
    sR, seR = ols(lr, la)
    # slope vs SB (SBd+SBb > 0), as in R4
    SB = SBd + SBb
    ms = m & (SB > 0)
    sSB, seSB = (ols(np.log10(SB[ms]), np.log10(a[ms])) if ms.sum() >= 4
                 else (np.nan, np.nan))
    sSBR, _ = (ols(np.log10(R[ms]), np.log10(SB[ms])) if ms.sum() >= 4
               else (np.nan, np.nan))
    out.update(sR=sR, seR=seR, sSB=sSB, seSB=seSB, sSBR=sSBR,
               la_med=float(np.median(la)), la_mean=float(np.mean(la)),
               la_outer=float(la[-1]), rmed=float(np.median(lr)),
               rmin=float(lr.min()), rmax=float(lr.max()),
               frac_pos=float((a[m] > 0).mean()),
               la_sd=float(np.std(la, ddof=1)) if n > 1 else np.nan)
    return out


def load_baseline():
    """The 153 SPARC galaxies of the pinned baseline + master-table properties."""
    mst = parse_master()
    dv = json.load(open(DATA))
    rec = {r["name"]: r for r in dv["canonical"] if r["set"] == "SPARC"}
    names = sorted(rec)
    return mst, rec, names


def build_sample(names=None, mst=None, ud=UD, ub=UB, nmin=4):
    """Rows: one dict per galaxy with rotmod + master properties + per-galaxy stats."""
    if mst is None:
        mst, rec, names_all = load_baseline()
    else:
        _, rec, names_all = load_baseline()
    if names is None:
        names = names_all
    rows = []
    for g in names:
        P = read_points(g)
        if P is None:
            continue
        R, Vo, eV, Vg, Vd, Vb, SBd, SBb = P.T
        st = gal_stats(R, Vo, eV, Vg, Vd, Vb, SBd, SBb, ud, ub, nmin)
        if st["n"] < nmin:
            continue
        r = dict(name=g)
        r.update(st)
        mm = mst[g]
        r.update(T=mm["T"], Inc=mm["Inc"], Reff=mm["Reff"], SBeff=mm["SBeff"],
                 Rdisk=mm["Rdisk"], SBdisk=mm["SBdisk"], Vflat=mm["Vflat"],
                 Q=mm["Q"], D=mm["D"], L36=mm["L36"], RHI=mm["RHI"])
        r.update(fg=rec[g]["fg"], Mb=rec[g]["Mb_tot"], Sigma_b=rec[g]["Sigma_b"],
                 yN=rec[g]["yN"], V_b=rec[g]["V_b"], Rpinned=rec[g]["R"])
        r["router"] = float(R.max())
        r["npts_r"] = int(len(R))
        rows.append(r)
    return rows


def arr(rows, k):
    return np.array([r[k] for r in rows], float)


# ---------------------------------------------------------------------------
# common-radius machinery: evaluate each galaxy's log10 a0_eff(log10 R) curve at
# a fixed radius (absolute, or in units of Rdisk / Reff) with a local linear fit.
# ---------------------------------------------------------------------------
def interp_at(lr, la, x, k=2):
    """local linear interpolation of la(lr) at x; NaN unless bracketed."""
    if len(lr) < 2 or x < lr.min() or x > lr.max():
        return np.nan
    i = int(np.searchsorted(lr, x))
    lo = max(0, i - k)
    hi = min(len(lr), i + k)
    if hi - lo < 2:
        return np.nan
    b = np.polyfit(lr[lo:hi], la[lo:hi], 1)
    return float(np.polyval(b, x))


def curve_rows(names=None, ud=UD, ub=UB, nmin=4):
    """per-galaxy (lr, la, lsb, logRdisk, logReff, name) on the a0_eff>0 points."""
    mst, rec, names_all = load_baseline()
    if names is None:
        names = names_all
    out = []
    for g in names:
        P = read_points(g)
        if P is None:
            continue
        R, Vo, eV, Vg, Vd, Vb, SBd, SBb = P.T
        a = a0eff(gobss(R, Vo), gbars(R, Vg, Vd, Vb, ud, ub))
        m = (a > 0) & (R > 0) & np.isfinite(a)
        if m.sum() < nmin:
            continue
        out.append(dict(name=g, lr=np.log10(R[m]), la=np.log10(a[m]),
                        lsb=float(np.log10(mst[g]["SBeff"])),
                        lrd=np.log10(mst[g]["Rdisk"]), lreff=np.log10(mst[g]["Reff"])))
    return out


def synthetic_rows(names=None, gen=None, noise=1.0, rng=None, ud=UD, ub=UB, nmin=4):
    """same rows but with Vobs from the a0-line applied to the generator's gbar.

    `gen(d)` must return a BARYONIC acceleration (m/s^2); the true law applied to it is
    the a0-line gobs^2 - gbar^2 = a0 gbar, so that a0_eff evaluates back to exactly a0
    whenever the measured mass model equals the generator's.
    """
    mst, rec, names_all = load_baseline()
    if names is None:
        names = names_all
    rng = rng if rng is not None else np.random.default_rng(1)
    out = []
    for g in names:
        P = read_points(g)
        if P is None:
            continue
        R, Vo, eV, Vg, Vd, Vb, SBd, SBb = P.T
        gbar = gbars(R, Vg, Vd, Vb, ud, ub)
        gbar_true = gen(dict(R=R, Vg=Vg, Vd=Vd, Vb=Vb, gbar=gbar,
                             SBeff=mst[g]["SBeff"], Rdisk=mst[g]["Rdisk"],
                             Reff=mst[g]["Reff"], name=g))
        gobs = vobs_from_a0line(gbar_true, A0)
        Vnew = np.sqrt(gobs * R * KPC / 1e6)
        if noise:
            Vnew = Vnew + noise * eV * rng.standard_normal(len(Vnew))
        a = a0eff(gobss(R, Vnew), gbar)
        m = (a > 0) & (R > 0) & np.isfinite(a)
        if m.sum() < nmin:
            continue
        out.append(dict(name=g, lr=np.log10(R[m]), la=np.log10(a[m]),
                        lsb=float(np.log10(mst[g]["SBeff"])),
                        lrd=np.log10(mst[g]["Rdisk"]), lreff=np.log10(mst[g]["Reff"])))
    return out


def fixed_r_slope(rows, x0, mode="abs", k=2, min_n=25):
    """SBeff slope of log10 a0_eff evaluated at a common radius.
    mode 'abs': x0 = log10(R/kpc); 'rd': x0 = log10(R/Rdisk); 'reff': R/Reff."""
    xs, ys = [], []
    for r in rows:
        if mode == "abs":
            v = r["lr"] - x0
        elif mode == "rd":
            v = r["lr"] - r["lrd"] - x0
        else:
            v = r["lr"] - r["lreff"] - x0
        y = interp_at(v, r["la"], 0.0, k)
        if np.isfinite(y):
            xs.append(r["lsb"]); ys.append(y)
    if len(xs) < min_n:
        return dict(n=len(xs), slope=np.nan, se=np.nan)
    s, se = ols(np.array(xs), np.array(ys))
    return dict(n=len(xs), slope=s, se=se)


def per_galaxy_slope(rows, mode="abs"):
    """within-galaxy slope per dex in log R (mode abs) or log(R/Rdisk) (mode frac)."""
    out = []
    for r in rows:
        x = r["lr"] if mode == "abs" else r["lr"] - r["lrd"]
        out.append(ols(x, r["la"])[0])
    return np.array(out, float)


if __name__ == "__main__":
    mst, rec, names = load_baseline()
    print("baseline SPARC galaxies:", len(names), "| master rows:", len(mst))
    rows = build_sample()
    print("rows with >=4 a0eff>0 points:", len(rows))
    sR = arr(rows, "sR")
    print("mean sR %.4f  sd %.4f  se %.4f  frac>0 %.3f"
          % (sR.mean(), sR.std(ddof=1), sR.std(ddof=1) / np.sqrt(len(sR)), (sR > 0).mean()))

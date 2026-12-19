#!/usr/bin/env python3
"""R7 shared machinery: loader, estimator, per-galaxy SB slope, weighting zoo.

Information only; no gate word; footings never pooled.  Nothing outside this
directory is written.

Estimator (verbatim from R3/R4/R5/R6 and the task statement):
    gbar = (Vgas^2 + Ud*Vdisk^2 + Ub*Vbul^2) * 1e6 / (R_kpc * KPC)
    gobs = Vobs^2 * 1e6 / (R_kpc * KPC)
    a0_eff/a0 = (gbar/a0) * y * (y-1),        y = gobs/gbar
i.e. a0_eff = gobs*(gobs-gbar)/gbar  (the "form-B"/simple-mu single-point inversion).
"""
import json
import os
import subprocess

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"],
                      capture_output=True, text=True).stdout.strip()
SP = os.path.join(ROOT, "closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc")
A0 = 9.360324825027975e-11
ALT = 1.1312035414413022e-10
KPC = 3.0856775814913673e19
UD, UB = 0.5, 0.7

# estimator-relevant cut thresholds, exactly the CL3A/R6 ones
NMIN = 4
SBSIG_MIN = 0.05


def load_rows():
    dv = json.load(open(os.path.join(
        ROOT, "qwen_4_push/AGENTS_2026_12_12/QW11_MONKEY_REPIN/pinned/data_v3.json")))
    return [r for r in dv["canonical"] if r["set"] == "SPARC"]


def load_master():
    mst = {}
    for l in open(os.path.join(SP, "SPARC_Lelli2016c.mrt")):
        f = l.split()
        if len(f) >= 19:
            try:
                mst[f[0]] = dict(T=float(f[1]), D=float(f[2]), Inc=float(f[5]),
                                 Reff=float(f[9]), SBeff=float(f[10]),
                                 Rdisk=float(f[11]), SBdisk=float(f[12]),
                                 Vflat=float(f[15]), Q=int(f[17]))
            except Exception:
                pass
    return mst


_RCACHE = {}


def rotmod(g):
    if g in _RCACHE:
        return _RCACHE[g]
    P = []
    for line in open(os.path.join(SP, "rotmod", g + "_rotmod.dat")):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        if len(f) >= 8:
            P.append([float(x) for x in f[:8]])
    _RCACHE[g] = np.array(P)
    return _RCACHE[g]


def gbar_gobs(P, ud=UD, ub=UB):
    R, Vo, eV, Vg, Vd, Vb, SBd, SBb = P.T
    gbar = (Vg ** 2 + ud * Vd ** 2 + ub * Vb ** 2) * 1e6 / (R * KPC)
    gobs = Vo ** 2 * 1e6 / (R * KPC)
    return gbar, gobs


def a0eff(gbar, gobs, a0=A0, est="formB"):
    """a0_eff/a0 (dimensionless).  Three single-point inversions:
    formB    : a0_eff = gobs(gobs-gbar)/gbar      (the record's estimator, exact for
               the law gobs(gobs-gbar) = a0 gbar)
    a0line   : a0_eff = (gobs^2-gbar^2)/gbar      (exact for gobs^2-gbar^2 = a0 gbar)
    simplemu : a0_eff = gobs-gbar                 (exact for gobs = gbar + a0)
    """
    y = gobs / gbar
    if est == "formB":
        return (gbar / a0) * y * (y - 1.0)
    if est == "a0line":
        return (gbar / a0) * (y * y - 1.0)
    if est == "simplemu":
        return (gobs - gbar) / a0
    raise ValueError(est)


def law_gobs(gbar, law, a0=A0):
    """The true gobs under a constant-a0 law."""
    if law == "a0line":
        return np.sqrt(gbar ** 2 + a0 * gbar)
    if law == "simplemu":
        return gbar + a0
    if law == "formB":
        # gobs(gobs-gbar) = a0 gbar  ->  y = (1+sqrt(1+4a0/gbar))/2
        return gbar * (1.0 + np.sqrt(1.0 + 4.0 * a0 / gbar)) / 2.0
    raise ValueError(law)


def ols(x, y):
    n = len(x)
    X = np.column_stack([np.ones(n), x])
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    r = y - X @ b
    s2 = r @ r / (n - 2)
    se = np.sqrt(np.linalg.inv(X.T @ X)[1, 1] * s2)
    return float(b[1]), float(se)


def gal_slope(SB, a, nmin=NMIN, sbsig_min=SBSIG_MIN, drop_pos=False, sb_floor=False):
    """Per-galaxy OLS slope of log10 a0_eff on log10 SB with the CL3A cuts.

    drop_pos : ignore the a0_eff>0 cut by using log10|a0_eff| and a sign flag
               (returns slope on log|a|, used only for the cut-ablation table).
    sb_floor : retain SB==0 points by flooring SB at the galaxy's smallest
               positive SB (sensitivity check on the SB>0 cut).
    """
    if sb_floor:
        pos = SB[SB > 0]
        if len(pos):
            SB = np.where(SB <= 0, pos.min(), SB)
    if drop_pos:
        m = (SB > 0) & np.isfinite(a) & (a != 0)
    else:
        m = (a > 0) & (SB > 0)
    n = int(m.sum())
    if n < nmin:
        return None
    lx = np.log10(SB[m])
    ly = np.log10(np.abs(a[m])) if drop_pos else np.log10(a[m])
    if lx.std(ddof=1) < sbsig_min:
        return None
    b, se = ols(lx, ly)
    return dict(slope=b, se=se, n=n, var=float(np.var(lx, ddof=1)))


def zoo(S, N, VAR, SE):
    """The full weighting zoo on per-galaxy slopes."""
    S, N, VAR, SE = map(np.asarray, (S, N, VAR, SE))
    nG = len(S)
    w = 1.0 / SE ** 2
    mu_fe = float((w * S).sum() / w.sum())
    Q = float((w * (S - mu_fe) ** 2).sum())
    df = nG - 1
    C = float(w.sum() - (w ** 2).sum() / w.sum())
    tau2 = max(0.0, (Q - df) / C)
    wr = 1.0 / (SE ** 2 + tau2)
    out = dict(
        n_gal=int(nG), n_pts=int(N.sum()),
        unweighted_mean=float(S.mean()),
        unweighted_se=float(S.std(ddof=1) / np.sqrt(nG)),
        sd_slopes=float(S.std(ddof=1)),
        median=float(np.median(S)),
        neg_frac=float((S < 0).mean()),
        pooled_fe=float((VAR * N * S).sum() / (VAR * N).sum()),
        n_weighted=float((N * S).sum() / N.sum()),
        ivw_mean=float((S / SE ** 2).sum() / (1 / SE ** 2).sum()),
        ivw_se=float(np.sqrt(1 / np.sum(1 / SE ** 2))),
        Q=Q, tau2=float(tau2),
        random_effects_mean=float((wr * S).sum() / wr.sum()),
        random_effects_se=float(np.sqrt(1 / wr.sum())),
        median_se_per_gal=float(np.median(SE)),
    )
    out["q_over_df"] = out["Q"] / df if df > 0 else float("nan")
    return out


def collect(rows, law, seed=None, noise=True, a0=A0, sb_mode="real",
            nmin=NMIN, sbsig_min=SBSIG_MIN, drop_pos=False, sb_floor=False,
            return_per_gal=False, est="formB", nscale=1.0, ud=UD, ub=UB):
    """One realisation of the pipeline.

    law      : 'a0line' (gobs^2 - gbar^2 = a0 gbar) or 'simplemu' (gobs = gbar + a0)
    sb_mode  : 'real' | 'shuffle' (permute SB pairs within each galaxy, observed Vobs
               kept) | 'reverse' (reverse SB order in radius) | 'transplant'
               (donor galaxy's rank-ordered log SB profile, observed Vobs kept)
    """
    rng = np.random.default_rng(seed)
    donors = [r["name"] for r in rows]
    S, N, VAR, SE = [], [], [], []
    pg = []
    for r in rows:
        g = r["name"]
        P = rotmod(g)
        R, Vo, eV, Vg, Vd, Vb, SBd, SBb = P.T
        gbar, gobs = gbar_gobs(P, ud=ud, ub=ub)
        SBd_u, SBb_u = SBd.copy(), SBb.copy()
        if sb_mode == "shuffle":
            idx = rng.permutation(len(R))
            SBd_u, SBb_u = SBd[idx], SBb[idx]
        elif sb_mode == "reverse":
            SBd_u, SBb_u = SBd[::-1], SBb[::-1]
        elif sb_mode == "transplant":
            dn = donors[rng.integers(len(donors))]
            Pd = rotmod(dn)
            if len(Pd) == len(P):
                SBd_u, SBb_u = Pd[:, 6].copy(), Pd[:, 7].copy()
            else:
                # rank-matched transfer of the donor's SB profile onto this R grid
                lsd = np.log10(Pd[:, 6] + Pd[:, 7] + 1e-3)
                o = np.argsort(lsd)
                q = np.interp(np.linspace(0, 1, len(R)),
                              np.linspace(0, 1, len(o)), lsd[o])
                SB_tot = 10 ** q
                fd = Pd[o, 6] / np.maximum(Pd[o, 6] + Pd[o, 7], 1e-30)
                fdisk = np.interp(np.linspace(0, 1, len(R)),
                                  np.linspace(0, 1, len(o)), fd)
                SBd_u, SBb_u = SB_tot * fdisk, SB_tot * (1 - fdisk)
        SB = SBd_u + SBb_u

        if law == "real":
            Vobs = Vo.copy()
        else:
            gt = law_gobs(gbar, law, a0=a0)
            Vt = np.sqrt(gt * R * KPC / 1e6)
            Vobs = Vt + (rng.normal(0.0, 1.0, len(Vt)) * eV * nscale if noise else 0.0)
        gobs_u = Vobs ** 2 * 1e6 / (R * KPC)
        a = a0eff(gbar, gobs_u, a0=a0, est=est)
        r1 = gal_slope(SB, a, nmin=nmin, sbsig_min=sbsig_min,
                       drop_pos=drop_pos, sb_floor=sb_floor)
        if r1 is None:
            continue
        S.append(r1["slope"]); N.append(r1["n"]); VAR.append(r1["var"]); SE.append(r1["se"])
        pg.append(dict(name=g, slope=r1["slope"], se=r1["se"], n=r1["n"],
                       var=r1["var"], gbar_mean=float(np.nanmedian(gbar)),
                       gbar_u=float(np.nanmedian(gbar / a0)),
                       logMb=float(np.log10(r["Mb_tot"])) if r.get("Mb_tot") else float("nan")))
    S, N, VAR, SE = map(np.array, (S, N, VAR, SE))
    z = zoo(S, N, VAR, SE)
    z["law"] = law
    z["sb_mode"] = sb_mode
    z["noise"] = bool(noise)
    z["seed"] = seed
    if return_per_gal:
        z["per_gal"] = pg
    return z

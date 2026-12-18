#!/usr/bin/env python3
"""Replication (reduced) of arXiv:2612.25635 (da Silva): per-galaxy free a0 in MOND,
three noise models (independent / error floor / correlated GP), hierarchical fit of
(mu, beta, sigma_int). MAP + Laplace instead of importance sampling.

Catalog: SPARC_Lelli2016c.mrt + rotmod.
"""
import os, sys, glob, numpy as np
from scipy.optimize import minimize

SP = "/Users/carlzimmerman/new_physics/zimmerman-formula/closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc"
MST = os.path.join(SP, "SPARC_Lelli2016c.mrt")
ROT = os.path.join(SP, "rotmod")


def parse_master():
    IL = open(MST).read().splitlines()
    out = {}
    for l in IL:
        v = l.split()
        if len(v) < 19:
            continue
        try:
            rec = dict(
                name=v[0], T=int(v[1]), D=float(v[2]), eD=float(v[3]), fD=int(v[4]),
                Inc=float(v[5]), eInc=float(v[6]), L=float(v[7]), eL=float(v[8]),
                Reff=float(v[9]), SBeff=float(v[10]), Rdisk=float(v[11]), SBdisk=float(v[12]),
                MHI=float(v[13]), RHI=float(v[14]), Vflat=float(v[15]), eVflat=float(v[16]),
                Q=int(v[17]),
            )
            float(rec["SBeff"]); float(rec["Inc"]); int(rec["Q"])
        except Exception:
            continue
        out[v[0]] = rec
    return out


def read_rot(name):
    p = os.path.join(ROT, name + "_rotmod.dat")
    if not os.path.exists(p):
        # try case-insensitive / alternate
        cands = glob.glob(os.path.join(ROT, name + "*_rotmod.dat"))
        if not cands:
            return None
        p = cands[0]
    rows = []
    for l in open(p):
        if l.startswith("#") or not l.strip():
            continue
        v = l.split()
        if len(v) < 6:
            continue
        rows.append([float(x) for x in v[:6]])
    a = np.array(rows)
    if len(a) == 0:
        return None
    return dict(R=a[:, 0], Vo=a[:, 1], eV=a[:, 2], Vg=a[:, 3], Vd=a[:, 4], Vb=a[:, 5])


def nu_mcgaugh(y):
    # y = g_bar/a0 ; nu = 1/(1-exp(-sqrt(y)))
    return 1.0 / (1.0 - np.exp(-np.sqrt(np.maximum(y, 1e-30))))


def model_v(Vo, eV, Vg, Vd, Vb, R, D0, eD, Inc0, eInc, theta, noise):
    """theta: log10 a0, log10 Ud, log10 Ub, log10 Ug, log10 d, inc, noise param(s)"""
    la0, lUd, lUb, lUg, ld, inc = theta[:6]
    a0 = 10.0 ** la0
    d = 10.0 ** ld
    Ud, Ub, Ug = 10.0 ** lUd, 10.0 ** lUb, 10.0 ** lUg
    Vbar2 = d * (Ud * Vd ** 2 + Ub * Vb ** 2 + Ug * Vg * np.abs(Vg))
    Rr = d * R
    gbar = np.abs(Vbar2) / Rr  # km^2 s^-2 kpc^-1
    # convert to m/s^2: 1 km^2 s^-2 kpc^-1 = 1e6 m^2 s^-2 / (3.0857e19 m) = 3.2408e-14 m/s^2
    gbar_m = gbar * 3.240779289e-14
    y = gbar_m / a0
    nu = nu_mcgaugh(y)
    Vmod2 = nu * Vbar2
    Vmod = np.sqrt(np.maximum(Vmod2, 1e-30))
    # predicted observed (deprojected as catalogued at i0)
    Vp = Vmod * np.sin(np.radians(inc)) / np.sin(np.radians(Inc0))
    r = Vo - Vp
    N = len(Vo)
    if noise == "independent":
        K = np.diag(eV ** 2)
    elif noise == "floor":
        s = 10.0 ** theta[6]
        K = np.diag(eV ** 2 + s ** 2)
    elif noise == "correlated":
        A = 10.0 ** theta[6]
        ell = 10.0 ** theta[7]
        K = np.diag(eV ** 2) + A ** 2 * np.exp(-(R[:, None] - R[None, :]) ** 2 / (2.0 * ell ** 2))
    return r, K, N


def logpost(theta, Vo, eV, Vg, Vd, Vb, R, D0, eD, Inc0, eInc, noise, bounds):
    lp = 0.0
    # priors (in log10 params, Gaussian)
    la0, lUd, lUb, lUg, ld, inc = theta[:6]
    lp += -0.5 * ((lUd - np.log10(0.5)) / 0.1) ** 2
    lp += -0.5 * ((lUb - np.log10(0.7)) / 0.1) ** 2
    lp += -0.5 * ((lUg - 0.0) / 0.04) ** 2
    sigd = np.log10(1.0 + (eD / D0 if D0 > 0 else 0.1))
    lp += -0.5 * ((ld - 0.0) / max(sigd, 1e-3)) ** 2
    lp += -0.5 * ((inc - Inc0) / max(eInc, 0.5)) ** 2
    for i in range(len(theta)):
        if theta[i] < bounds[i][0] or theta[i] > bounds[i][1]:
            return -np.inf
    r, K, N = model_v(Vo, eV, Vg, Vd, Vb, R, D0, eD, Inc0, eInc, theta, noise)
    try:
        L = np.linalg.cholesky(K)
    except np.linalg.LinAlgError:
        return -np.inf
    z = np.linalg.solve(L, r)
    logdet = 2.0 * np.sum(np.log(np.diag(L)))
    lnL = -0.5 * (z @ z) - 0.5 * logdet - 0.5 * N * np.log(2 * np.pi)
    return lp + lnL


def fit_galaxy(name, rec, noise):
    rc = read_rot(name)
    if rc is None:
        return None
    mk = np.ones(len(rc["R"]), bool)
    if mk.sum() < 3:
        return None
    Vo, eV, Vg, Vd, Vb, R = rc["Vo"][mk], rc["eV"][mk], rc["Vg"][mk], rc["Vd"][mk], rc["Vb"][mk], rc["R"][mk]
    D0, eD, Inc0, eInc = rec["D"], rec["eD"], rec["Inc"], rec["eInc"]
    has_bulge = np.any(Vb > 0)
    medsp = np.median(np.diff(R)) if len(R) > 1 else R[0]
    b0 = [-12.0, -8.0]
    bounds = [b0, [-1.5, 1.0], [-1.5, 1.0], [-0.3, 0.3], [-0.6, 0.6], [5.0, 90.0]]
    if noise == "floor":
        bounds += [[-1.0, 2.0]]
    elif noise == "correlated":
        bounds += [[np.log10(0.1), np.log10(50.0)],
                   [np.log10(max(0.1 * medsp, 0.05)), np.log10(max(0.5 * R.max(), 0.2))]]
    x0 = [-10.0, np.log10(0.5), np.log10(0.7), 0.0, 0.0, Inc0]
    if noise == "floor":
        x0 += [np.log10(3.0)]
    elif noise == "correlated":
        x0 += [np.log10(5.0), np.log10(max(medsp, 1.0))]
    args = (Vo, eV, Vg, Vd, Vb, R, D0, eD, Inc0, eInc, noise, bounds)
    best = None
    for start in (x0,):
        res = minimize(lambda t: -logpost(t, *args), start, method="L-BFGS-B",
                       bounds=bounds, options=dict(maxiter=400, ftol=1e-9, gtol=1e-5))
        if best is None or res.fun < best.fun:
            best = res
    th = best.x
    # Hessian via finite differences (central)
    n = len(th)
    H = np.zeros((n, n))
    f0 = logpost(th, *args)
    eps = np.maximum(1e-3 * np.abs(th), 1e-3)
    # use smaller steps
    eps = np.full(n, 1e-3)
    for i in range(n):
        for j in range(i, n):
            ei = np.zeros(n); ej = np.zeros(n)
            ei[i] = eps[i]; ej[j] = eps[j]
            fpp = logpost(th + ei + ej, *args)
            fpm = logpost(th + ei - ej, *args)
            fmp = logpost(th - ei + ej, *args)
            fmm = logpost(th - ei - ej, *args)
            H[i, j] = H[j, i] = (fpp - fpm - fmp + fmm) / (4 * eps[i] * eps[j])
    Hneg = -H
    try:
        cov = np.linalg.inv(Hneg)
        s0 = np.sqrt(max(cov[0, 0], 1e-12))
    except np.linalg.LinAlgError:
        s0 = np.nan
    return dict(name=name, la0=th[0], s0=s0, theta=th, fun=best.fun, n=len(Vo),
                SBeff=rec["SBeff"], D=D0, eD=eD)


def hierarchical(res, label):
    m = np.array([r["la0"] for r in res])
    s = np.array([r["s0"] for r in res])
    ok = np.isfinite(s) & (s > 0) & (s < 2.0)
    m, s = m[ok], s[ok]
    xs = np.array([np.log10(r["SBeff"]) for r in res])[ok]
    dx = xs - xs.mean()
    def nll(p):
        mu, beta, lnsig = p
        sig2 = np.exp(lnsig) ** 2
        v = sig2 + s ** 2
        return 0.5 * np.sum(np.log(v) + (m - mu - beta * dx) ** 2 / v)
    best = None
    for st in ([ -10.0, 0.1, np.log(0.2)], [-10.1, 0.0, np.log(0.4)]):
        r = minimize(nll, st, method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-6, fatol=1e-6))
        if best is None or r.fun < best.fun:
            best = r
    mu, beta, lnsig = best.x
    # errors via numerical Hessian
    n = 3; H = np.zeros((n, n)); eps = 1e-3
    for i in range(n):
        for j in range(n):
            ei = np.zeros(n); ej = np.zeros(n); ei[i] = eps; ej[j] = eps
            H[i, j] = (nll(best.x + ei + ej) - nll(best.x + ei - ej) - nll(best.x - ei + ej) + nll(best.x - ei - ej)) / (4 * eps * eps)
    cov = np.linalg.inv(H)
    err = np.sqrt(np.diag(cov))
    print(f"[{label}] n={len(m)}  a0={10**mu:.3e} ({mu:.3f}+-{err[0]:.3f})  beta={beta:+.3f}+-{err[1]:.3f}  sigma_int={np.exp(lnsig):.3f} dex")
    return mu, beta, np.exp(lnsig), err


if __name__ == "__main__":
    master = parse_master()
    print("master rows", len(master))
    base = [g for g, r in master.items() if r["Q"] != 3 and r["Inc"] >= 30.0]
    print("baseline (Q!=3, Inc>=30)", len(base))
    npts = 0
    for g in base:
        rc = read_rot(g)
        if rc is not None:
            npts += len(rc["R"])
    print("points", npts)
    noise = sys.argv[1] if len(sys.argv) > 1 else "independent"
    res = []
    for i, g in enumerate(base):
        r = fit_galaxy(g, master[g], noise)
        if r is not None:
            res.append(r)
        if i % 25 == 0:
            print(i, g, r["la0"] if r else None, r["s0"] if r else None, flush=True)
    import json
    out = [dict(name=r["name"], la0=float(r["la0"]), s0=float(r["s0"]), SBeff=r["SBeff"]) for r in res]
    json.dump(out, open(f"/Users/carlzimmerman/.hermes/cache/scratch/sb_rep_{noise}.json", "w"))
    hierarchical(res, noise)

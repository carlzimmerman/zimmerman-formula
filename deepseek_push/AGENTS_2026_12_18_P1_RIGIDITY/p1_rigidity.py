#!/usr/bin/env python3
"""P1 — the rigidity test (CL4 §7): re-fit the 153 SPARC baseline curves with a free per-galaxy
a0, but with the mass-to-light ratios (Ud=0.5, Ub=0.7, Ug=1) and the distance FIXED at the
catalogue values (no per-galaxy M/L or distance freedom), so SBeff and a fitted M/L cannot
co-vary. If a0 is rigid, any residual SBeff slope after removing that freedom is an estimator
artefact; if the slope survives at >= ~0.10 dex/dex it is not.

Same likelihood / noise models / hierarchical model as sb_rep.py (arXiv:2612.25635 replication).
Usage: python3 p1_rigidity.py <noise: independent|floor|correlated>
"""
import os, sys, glob, json, subprocess, numpy as np
from scipy.optimize import minimize

SP = os.path.join(subprocess.run(["git", "-C", os.path.dirname(os.path.abspath(__file__)), "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip(), "closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc")
MST = os.path.join(SP, "SPARC_Lelli2016c.mrt")
ROT = os.path.join(SP, "rotmod")


def parse_master():
    out = {}
    for l in open(MST).read().splitlines():
        v = l.split()
        if len(v) < 19:
            continue
        try:
            rec = dict(name=v[0], T=int(v[1]), D=float(v[2]), eD=float(v[3]), fD=int(v[4]),
                       Inc=float(v[5]), eInc=float(v[6]), L=float(v[7]), eL=float(v[8]),
                       Reff=float(v[9]), SBeff=float(v[10]), Rdisk=float(v[11]), SBdisk=float(v[12]),
                       MHI=float(v[13]), RHI=float(v[14]), Vflat=float(v[15]), eVflat=float(v[16]),
                       Q=int(v[17]))
            float(rec["SBeff"]); float(rec["Inc"]); int(rec["Q"])
        except Exception:
            continue
        out[v[0]] = rec
    return out


def read_rot(name):
    p = os.path.join(ROT, name + "_rotmod.dat")
    if not os.path.exists(p):
        c = glob.glob(os.path.join(ROT, name + "*_rotmod.dat"))
        if not c:
            return None
        p = c[0]
    rows = []
    for l in open(p):
        if l.startswith("#") or not l.strip():
            continue
        v = l.split()
        if len(v) < 6:
            continue
        rows.append([float(x) for x in v[:6]])
    a = np.array(rows)
    return None if len(a) == 0 else dict(R=a[:, 0], Vo=a[:, 1], eV=a[:, 2], Vg=a[:, 3], Vd=a[:, 4], Vb=a[:, 5])


def nu_mcgaugh(y):
    return 1.0 / (1.0 - np.exp(-np.sqrt(np.maximum(y, 1e-30))))


def model_v(Vo, eV, Vg, Vd, Vb, R, Inc0, theta, noise):
    """theta: log10 a0, inc, noise params. Ud=0.5, Ub=0.7, Ug=1, d=1 FIXED."""
    la0, inc = theta[0], theta[1]
    a0 = 10.0 ** la0
    Vbar2 = 0.5 * Vd ** 2 + 0.7 * Vb ** 2 + Vg * np.abs(Vg)
    gbar_m = np.abs(Vbar2) / R * 3.240779289e-14
    y = gbar_m / a0
    Vmod = np.sqrt(np.maximum(nu_mcgaugh(y) * Vbar2, 1e-30))
    Vp = Vmod * np.sin(np.radians(inc)) / np.sin(np.radians(Inc0))
    r = Vo - Vp
    N = len(Vo)
    if noise == "independent":
        K = np.diag(eV ** 2)
    elif noise == "floor":
        s = 10.0 ** theta[2]
        K = np.diag(eV ** 2 + s ** 2)
    else:  # correlated
        A = 10.0 ** theta[2]
        ell = 10.0 ** theta[3]
        K = np.diag(eV ** 2) + A ** 2 * np.exp(-(R[:, None] - R[None, :]) ** 2 / (2.0 * ell ** 2))
    return r, K, N


def logpost(theta, Vo, eV, Vg, Vd, Vb, R, Inc0, eInc, noise, bounds):
    for i in range(len(theta)):
        if theta[i] < bounds[i][0] or theta[i] > bounds[i][1]:
            return -np.inf
    inc = theta[1]
    lp = -0.5 * ((inc - Inc0) / max(eInc, 0.5)) ** 2
    r, K, N = model_v(Vo, eV, Vg, Vd, Vb, R, Inc0, theta, noise)
    try:
        L = np.linalg.cholesky(K)
    except np.linalg.LinAlgError:
        return -np.inf
    z = np.linalg.solve(L, r)
    lnL = -0.5 * (z @ z) - np.sum(np.log(np.diag(L))) - 0.5 * N * np.log(2 * np.pi)
    return lp + lnL


def fit_galaxy(name, rec, noise):
    rc = read_rot(name)
    if rc is None or len(rc["R"]) < 3:
        return None
    Vo, eV, Vg, Vd, Vb, R = rc["Vo"], rc["eV"], rc["Vg"], rc["Vd"], rc["Vb"], rc["R"]
    Inc0, eInc = rec["Inc"], rec["eInc"]
    medsp = np.median(np.diff(R)) if len(R) > 1 else R[0]
    bounds = [[-12.0, -8.0], [5.0, 90.0]]
    if noise == "floor":
        bounds += [[-1.0, 2.0]]
        x0 = [-10.0, Inc0, np.log10(3.0)]
    elif noise == "correlated":
        bounds += [[np.log10(0.1), np.log10(50.0)],
                   [np.log10(max(0.1 * medsp, 0.05)), np.log10(max(0.5 * R.max(), 0.2))]]
        x0 = [-10.0, Inc0, np.log10(5.0), np.log10(max(medsp, 1.0))]
    else:
        x0 = [-10.0, Inc0]
    args = (Vo, eV, Vg, Vd, Vb, R, Inc0, eInc, noise, bounds)
    best = minimize(lambda t: -logpost(t, *args), x0, method="L-BFGS-B", bounds=bounds,
                    options=dict(maxiter=400, ftol=1e-9, gtol=1e-5))
    th = best.x
    n = len(th)
    EPS = 1e-3
    H = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            ei = np.zeros(n); ej = np.zeros(n)
            ei[i] = EPS; ej[j] = EPS
            fpp = logpost(th + ei + ej, *args); fpm = logpost(th + ei - ej, *args)
            fmp = logpost(th - ei + ej, *args); fmm = logpost(th - ei - ej, *args)
            H[i, j] = H[j, i] = (fpp - fpm - fmp + fmm) / (4 * EPS * EPS)
    try:
        cov = np.linalg.inv(-H)
        s0 = float(np.sqrt(max(cov[0, 0], 1e-12)))
    except np.linalg.LinAlgError:
        s0 = float("nan")
    return dict(name=name, la0=float(th[0]), s0=s0, SBeff=rec["SBeff"], Inc=th[1])


def hierarchical(res, label):
    m = np.array([r["la0"] for r in res]); s = np.array([r["s0"] for r in res])
    ok = np.isfinite(s) & (s > 0) & (s < 2.0)
    m, s = m[ok], s[ok]
    xs = np.array([np.log10(r["SBeff"]) for r in res])[ok]
    dx = xs - xs.mean()

    def nll(p):
        mu, beta, lnsig = p
        v = np.exp(lnsig) ** 2 + s ** 2
        return 0.5 * np.sum(np.log(v) + (m - mu - beta * dx) ** 2 / v)

    best = None
    for st in ([-10.0, 0.1, np.log(0.2)], [-10.1, 0.0, np.log(0.4)]):
        r = minimize(nll, st, method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-6, fatol=1e-6))
        if best is None or r.fun < best.fun:
            best = r
    mu, beta, lnsig = best.x
    H = np.zeros((3, 3)); eps = 1e-3
    for i in range(3):
        for j in range(3):
            ei = np.zeros(3); ej = np.zeros(3); ei[i] = eps; ej[j] = eps
            H[i, j] = (nll(best.x + ei + ej) - nll(best.x + ei - ej) - nll(best.x - ei + ej) + nll(best.x - ei - ej)) / (4 * eps * eps)
    err = np.sqrt(np.diag(np.linalg.inv(H)))
    print(f"[P1 {label}] n={len(m)} a0={10**mu:.4e} ({mu:.3f}+-{err[0]:.3f}) beta={beta:+.4f}+-{err[1]:.4f} z={beta/err[1]:+.2f} sigma_int={np.exp(lnsig):.3f} dex")
    return dict(n=int(len(m)), mu=float(mu), mu_err=float(err[0]), beta=float(beta), beta_err=float(err[1]),
                z=float(beta / err[1]), sigma_int=float(np.exp(lnsig)))


if __name__ == "__main__":
    noise = sys.argv[1] if len(sys.argv) > 1 else "correlated"
    master = parse_master()
    base = [g for g, r in master.items() if r["Q"] != 3 and r["Inc"] >= 30.0]
    res = []
    for i, g in enumerate(sorted(base)):
        r = fit_galaxy(g, master[g], noise)
        if r is not None:
            res.append(r)
        if i % 25 == 0:
            print(i, g, res[-1]["la0"] if res else None, flush=True)
    out = hierarchical(res, noise)
    json.dump(dict(noise=noise, summary=out, rows=res),
              open(os.path.join(os.path.dirname(os.path.abspath(__file__)), f"p1_rigidity_{noise}.json"), "w"))

#!/usr/bin/env python3
"""XCS1 A1 post hoc, written after the answer was read; sets no word. python3 -W ignore -B xcs1_wide_after.py parts | gas | movers -> xcs1_wide_after_<mode>.out. kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import os, sys, numpy as np
from scipy.optimize import minimize
from scipy.stats import norm
import xcs1
from xcs1 import design, fit, LINE, HERE
from xcs1_wide import wide
O = []
def P(s): print(s, flush=True); O.append(s)
d = wide(); g = np.isfinite(d["v"]) & np.isfinite(d["LB"]) & np.isfinite(d["LX"]); LB, v, y, lim, a3, K, nm = (d[k][g] for k in ("LB", "v", "LX", "lim", "a3", "LK", "name")); X = design(LB, v); mode = sys.argv[1]; rng = np.random.default_rng(21)
def gasfit(LB, v, y, lim, stars=29.5):
    """gas a power law of starlight and speed, ordinary X-ray stars a fixed share of starlight added to it; scatter on the total"""
    X = design(LB, v); st = 10 ** (stars + LB); p0 = fit(X, y, lim)
    def nll(p):
        s = np.exp(np.clip(p[-1], -4, 2)); m = np.log10(10 ** np.clip(X @ p[:3], 30, 50) + st); t = (y - m) / s; return -(norm.logpdf(t[~lim]) - np.log(s)).sum() - norm.logcdf(t[lim]).sum() + .5 * (p[1] - 2) ** 2 / 9 + .5 * p[2] ** 2 / 400
    return minimize(nll, np.r_[p0[:3], np.log(p0[3])], method="Nelder-Mead", options=dict(maxiter=1500, xatol=.01, fatol=.01)).x
if mode == "parts":
    e = [xcs1.run(X, y, lim, 1000, np.random.default_rng(s))[1] for s in (2, 3, 4)]; P(f"the same run with other draws: errors {[round(x, 2) for x in e]}, upper edges {[round(1.31 + 2 * x, 2) for x in e]} against the line {LINE:.2f}")
    for n, s in (("log L_B below 10.0", LB < 10), ("log L_B 10.0 and more", LB >= 10), ("KND1's star masses, log L_B 10.1 to 10.8", (LB > 10.1) & (LB < 10.8)), ("KND1's star masses, log L_K 11.0 to 11.5", a3 & (K > 11) & (K < 11.5))):
        if (~lim[s]).sum() > 7: a, b, _ = xcs1.run(X[s], y[s], lim[s], 300, rng); P(f"{n}: n {s.sum()} ({(~lim[s]).sum()} detected), c {a[2]:.2f} +- {b:.2f}; (3.8 - c) / error {(LINE - a[2]) / b:+.1f}")
if mode == "gas":
    for n, s in (("all", np.ones(len(y), bool)), ("log L_B 10.0 and more", LB >= 10)):
        for st in (29.5, 29.2):
            c = gasfit(LB[s], v[s], y[s], lim[s], st); B = []
            for _ in range(60): i = rng.choice(np.flatnonzero(s), s.sum()); B.append(gasfit(LB[i], v[i], y[i], lim[i], st)[2])
            q = np.percentile(B, [16, 84]); P(f"gas fitted beside ordinary X-ray stars (log L = {st} + log L_B), {n}: c {c[2]:.2f} +- {1.2 * (q[1] - q[0]) / 2:.2f}, b {c[1]:.2f}")
if mode == "movers":
    w = fit(X, y, lim); ix = np.arange(len(y)); D = np.array([fit(X[ix != k], y[ix != k], lim[ix != k])[2] - w[2] for k in ix]); r = y - X @ w[:3]
    for k in np.argsort(-np.abs(D))[:8]: P(f"{nm[k]}: c without it {w[2] + D[k]:.2f}; log L_X {'<' if lim[k] else ''}{y[k]:.2f}, {r[k]:+.2f} dex from the fit; speed {v[k]:.0f} km/s, log L_B {LB[k]:.2f}")
open(os.path.join(HERE, f"xcs1_wide_after_{mode}.out"), "w").write("\n".join(O) + "\n")

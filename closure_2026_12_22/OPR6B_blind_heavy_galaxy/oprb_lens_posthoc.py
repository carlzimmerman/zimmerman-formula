#!/usr/bin/env python3
"""OPR6B, POST HOC and information only: the lensing chi2 by a direct route (no table, no spline, numerical integral over R), and which points
carry the misfit. Votes on nothing.   python3 -B oprb_lens_posthoc.py -> oprb_lens_posthoc.out"""
import json
import numpy as np
from scipy.optimize import minimize_scalar
import oprb_halo as H
from oprb_lens import data, EDGE, MASS
RR, DD, EE, CC = data(); L = []; R_ = json.load(open("oprb_lens_fit.json")); AJ = json.load(open("oprb_lens_added.json"))
def P(s): print(s, flush=True); L.append(s)
idx = [(b, i) for b in (0, 1) for i in range(7)]; C = np.array([[CC[2 + a, i, 2 + b, j] for b, j in idx] for a, i in idx]); Ci = np.linalg.inv(C); y = np.array([DD[2 + b, i] for b, i in idx]); er = np.sqrt(np.diag(C))
def direct(mu, d, f):
    out = []
    for b in (0, 1):
        r, m, _, _ = H.solve(10 ** (MASS["published"][b] + d), mu, f); r, m = r[0], m[0]; mid = np.sqrt(r[1:] * r[:-1]); dm = np.diff(m)
        def m2(R): return m[0] + (dm * np.where(mid <= R, 1.0, 1 - np.sqrt(np.clip(1 - (R / mid) ** 2, 0, 1)))).sum()
        for i in range(7):
            a, c = EDGE[i], EDGE[i + 1]; g = np.linspace(np.log(a), np.log(c), 201); v = np.array([m2(np.exp(x)) for x in g]); out.append((2 * (0.5 * (v[1:] + v[:-1]) * np.diff(g)).sum() - m2(c) + m2(a)) / (np.pi * (c * c - a * a)) / 1e6)
    return np.array(out)
P("POST HOC, information only."); P(f"largest correlation between two of the 14 points: {np.abs((C / np.outer(er, er))[~np.eye(14, dtype=bool)]).max():.3f}")
for f in H.FOOTS:
    row = R_[f]["rows"]["main"]; best = row["best"]
    for mu in (0, best):
        j = H.GRID.index(mu); fn = lambda d: (lambda q: q @ Ci @ q + (d / 0.2) ** 2)(y - direct(mu, d, f)); s = minimize_scalar(fn, bounds=(row["d"][j] - 0.05, row["d"][j] + 0.05), method="bounded", options=dict(xatol=5e-4)); m = direct(mu, s.x, f)
        P(f"{f} mu_K {mu:g}: direct chi2 {s.fun:.2f} at d {s.x:+.3f}; tables {row['chi2'][j]:.2f} at {row['d'][j]:+.3f}")
        P("   (data - model)/error, bin 3: " + " ".join(f"{x:+.1f}" for x in ((y - m) / er)[:7]) + " | bin 4: " + " ".join(f"{x:+.1f}" for x in ((y - m) / er)[7:])); P("   data/model,         bin 3: " + " ".join(f"{x:.2f}" for x in (y / m)[:7]) + " | bin 4: " + " ".join(f"{x:.2f}" for x in (y / m)[7:]))
open("oprb_lens_posthoc.out", "w").write("\n".join(L) + "\n")

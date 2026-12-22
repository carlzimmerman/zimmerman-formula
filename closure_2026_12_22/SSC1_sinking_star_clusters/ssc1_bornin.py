#!/usr/bin/env python3
"""SSC1 POST HOC (D12 d), no word: what if heavy clusters were simply born closer in?  Clusters above 9.6e5 Msun (the figure's brightest bin) start from the stars'
shape times h instead of s.   python3 -B ssc1_bornin.py WORLD [foot]      kappa = 1/2 FITTED. Adopts nothing."""
import json, os, sys
import numpy as np
from ssc1_fast import Fast, run_c, start, HERE
from ssc1_pool import masses
from ssc1_compare import table, pval
w, foot = sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else "canonical"; k = json.load(open(os.path.join(HERE, "ssc1_calibration.json")))[f"{w}_canonical"]; F = Fast(w, foot, k["C"], k["stop"], bsoft=0.005)
B = json.load(open(os.path.join(HERE, "ssc1_data.json")))["bins"]; y = np.log([b[3] / 1.9 for b in B]); HV = 9.64e5
for h in (1.0, 0.7, 0.5, 0.35, 0.25, 0.15):
    P = {}
    for s in (1, 1.5, 2, 3):
        rng = np.random.default_rng([4, int(s * 10), int(h * 100)]); x0, _ = start(F, s, 1, 20000, rng); nc = int(round(33 / np.mean(np.hypot(x0[0, :, 0], x0[0, :, 1]) < 3.8))); ng = max(8, int(1100 / nc)); m = masses(ng * nc, rng, 26.5).reshape(ng, nc); x, v = start(F, s, ng, nc, rng); xh, vh = start(F, h, ng, nc, rng); q = (m > HV)[..., None]; x, v = np.where(q, xh, x), np.where(q, vh, v)
        X, V, _ = run_c(F, x, v, m, 10.0, dt=0.002); r3 = np.linalg.norm(X, axis=2); u = rng.normal(size=(20, 3)); u /= np.linalg.norm(u, axis=1)[:, None]; al = np.einsum("rci,ki->rck", X, u); P[s] = dict(m=m.ravel(), P=(np.sqrt(np.maximum(r3[..., None] ** 2 - al ** 2, 0)) / 1.9).reshape(-1, 20))
    T = table(P, [tuple(b[:3]) for b in B], 26.5, np.random.default_rng(6)); p = pval(T, y); print(f"{w} {foot}: heavy clusters start at the stars' size x {h}: p {p[0]:.4f}, chi2 {p[3]:.1f}, -2lnL {p[1]:.1f} (others s {p[2]}); expected mean distance of the two brightest {1.9 * np.exp(T[p[2]][0][0]):.2f} kpc, found 0.20", flush=True)

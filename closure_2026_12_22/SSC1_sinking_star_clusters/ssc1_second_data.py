#!/usr/bin/env python3
"""SSC1 second data set, information only: the 20 clusters confirmed by speed, Haacke et al. 2025 (arXiv:2504.03132) table 2, read 2026-12-22 14:01. Same galaxy and mostly the
same clusters as the first set, so NOT an independent test: it checks membership and distances. The spectra cover the middle best, so faint clusters are missing far
out; that works against seeing bright ones closer in. V is taken as F606W + 0.1.   kappa = 1/2 FITTED. Adopts nothing."""
import numpy as np
from ssc1_compare import load, table, pval, word
M = np.array([22.0, 22.5, 22.8, 22.9, 23.0, 23.1, 23.2, 23.2, 23.4, 23.6, 23.7, 23.8, 23.8, 24.3, 24.5, 24.5, 24.7, 24.8, 25.2, 25.8]) + 0.1
R = np.array([.10, .10, 1.23, .44, .31, .42, .51, .85, .79, 1.03, .61, .43, .33, 1.32, .48, .30, 1.63, .70, .41, .66])
v = np.array([2137.8, 2143.5, 2130.0, 2168.8, 2147.5, 2156.0, 2131.3, 2131.5, 2164.8, 2167.0, 2176.7, 2171.0, 2129.5, 2142.2, 2104.6, 2201.8, 2178.7, 2180.4, 2104.5, 2221.5])
rng = np.random.default_rng(9); B = []
for a, b in ((21.5, 22.74), (22.74, 23.35), (23.35, 24.2), (24.2, 25.0)): k = (M > a) & (M <= b); B.append((a, b, int(k.sum()), float(R[k].mean())))
print("bins (V, V, number, mean distance / Re):", [(a, b, n, round(r, 3)) for a, b, n, r in B]); y = np.log([b[3] for b in B])
print("speed spread of the clusters, brighter and fainter half (raw):", v[:10].std(ddof=1).round(1), v[10:].std(ddof=1).round(1), "km/s")
for foot in ("canonical", "alt"):
    P = {w: pval(table(load(w, foot, "base"), [b[:3] for b in B], 26.5, rng), y) for w in "LHS"}; print(f"{foot}: " + "; ".join(f"{w} p {p[0]:.4f} chi2 {p[3]:.1f} s {p[2]}" for w, p in P.items()) + f" | S worse than L by {P['S'][1] - P['L'][1]:.1f}, than H by {P['S'][1] - P['H'][1]:.1f}; L worse than H by {P['L'][1] - P['H'][1]:.1f}")

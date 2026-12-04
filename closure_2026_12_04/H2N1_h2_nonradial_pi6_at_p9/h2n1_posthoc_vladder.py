#!/usr/bin/env python3
"""H2N1 POST HOC (DEPARTURES D5; not graded, written after the ladder miss was seen): lambda_min(V_l) on B4 / B5 at
nd = 16..96 in float64 (V = (M - 1) L-hat^-1 + diag(gamma Theta_i), same assembly as h2n1_numeric.spectrum_theta), beside
min_i gamma Theta_i and gamma Theta at the domain edge, to show what the smallest eigenvalue tracks.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import os, sys, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from h2n1_numeric import domain_profiles, theta_of_q, bg_lsb1
import mpmath as mp
from h2n1_numeric import tridiag, mpf_list, spectrum_theta

def vmin_float(rf, rc, l, gcell, M):
    n = len(rc)
    Vol = (rf[1:] ** 3 - rf[:-1] ** 3) / 3
    d = np.zeros(n); e = np.zeros(n - 1)
    for k in range(1, n):
        c = rf[k] ** 2 / (rc[k] - rc[k - 1]); d[k - 1] += c; d[k] += c; e[k - 1] -= c
    d[n - 1] += rf[n] ** 2 / (rf[n] - rc[n - 1])
    d += l * (l + 1) * (rf[1:] - rf[:-1])
    sq = np.sqrt(Vol)
    L = np.diag(d / Vol) + np.diag(e / (sq[:-1] * sq[1:]), 1) + np.diag(e / (sq[:-1] * sq[1:]), -1)
    V = (M - 1) * np.linalg.inv(L) + np.diag(gcell)
    return float(np.linalg.eigvalsh((V + V.T) / 2)[0])

out = {}
for foot in ("canonical", "alt"):
    for bg in ("B4", "B5"):
        for l in (0, 8):
            for br in ("lo", "hi"):
                row = {}
                for nd in (16, 20, 24, 32, 48, 64, 96):
                    rf, rc, rho_f, rho_c, gcell, M, mu2, info = domain_profiles(foot, bg, nd, br)
                    row[nd] = dict(vmin=vmin_float(rf, rc, l, gcell, M), gmin=float(gcell.min()), g_outer=float(gcell[-1]))
                out[f"{foot}|{bg}|l{l}|{br}"] = row
                print(foot, bg, l, br, " ".join(f"nd{nd}:{v['vmin']:.4g}(gmin {v['gmin']:.3g})" for nd, v in row.items()), flush=True)
json.dump(out, open(os.path.join(HERE, "h2n1_posthoc_vladder.json"), "w"), indent=1)

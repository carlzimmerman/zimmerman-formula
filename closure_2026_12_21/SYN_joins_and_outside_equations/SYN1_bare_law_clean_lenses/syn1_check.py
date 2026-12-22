#!/usr/bin/env python3
"""SYN1 check of the deciding number by a second route: no harness, no tables, no host term. For a point mass M_b under the bare law, far outside
sqrt(G M_b/a0), M(<r) = M_b/2 + r sqrt(M_b a0/G), so the excess surface density is sqrt(M_b a0/G)/(4 R) + M_b/(2 pi R^2).
    python3 -I -B syn1_check.py -> syn1_check.out      (needs NWT12R's blind_pop.npz and Li et al.'s files). Same lens list and masses as the lane."""
import json, math, os
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); R0 = os.path.abspath(os.path.join(H, "..", "..", "..")); D = os.path.join(R0, "_external_data/li2026_wlrotation_zenodo_25262072/unz/wlrotation-data/lensing/combined/clean1_delta_sigma")
a = np.genfromtxt(D + ".csv", delimiter=",", names=True); R, d = a[a.dtype.names[0]], a[a.dtype.names[1]]; C = np.load(D + "_covariance.npy"); V = os.path.join(R0, "closure_2026_12_21/NWT_new_ways_to_a_theory/NWT12R_blind_review")
p = np.load(os.path.join(V, "blind_pop.npz")); lm = p["lm"].astype(float); Mb = (10 ** lm + 10 ** (0.31 * lm + 6.63)) * 10 ** (-0.010 + 0.15 * p["qu"]); G, MS, PC = 6.6743e-11, 1.98847e30, 3.0857e16; J = json.load(open(os.path.join(V, "blind_ratio.json"))); out = []
k = (R >= 0.08) & (R <= 2.7); h = (64 - k.sum() - 2) / 63
for f, a0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
    r = R * 1e6 * PC; m = (np.sqrt(Mb * MS * a0 / G).mean() / (4 * r) + (Mb * MS).mean() / (2 * math.pi * r * r)) * PC ** 2 / MS; x = (d - m)[k]; c2 = h * x @ np.linalg.solve(C[np.ix_(k, k)], x); A = []
    for lo, hi in ((.08, .13), (.15, .25), (.28, .45), (.5, 1.1), (1.3, 2.7)): i = (R >= lo) & (R <= hi); w = np.linalg.solve(C[np.ix_(i, i)], m[i]); A.append(f"{w @ d[i] / (w @ m[i]):.3f}+-{(w @ m[i]) ** -.5:.3f}")
    b = next(v for q, v in J[f].items() if q.startswith("A GAMA"))["ABS_chi2"]; out.append(f"[{f}] law alone, Li et al.: {' '.join(A)}; chi2 {c2:.1f} on {k.sum()}; form B's stored chi2 (NWT12R) {b:.1f}; difference {c2 - b:+.1f} (line +9)")
print("\n".join(out)); open(os.path.join(H, "syn1_check.out"), "w").write("\n".join(out) + "\n")

#!/usr/bin/env python3
"""MFG2: are clusters that end at (almost) no distance kept in the prediction? MFG_CACHE=dir python3 -B mfg2_check_zero.py
For each base set: share of end distances below 3 pc and of missing numbers; then the emulated radius with every distance below 0.02 effective radii put at 0, at 1 pc and at 0.02 effective radii: if clusters at 0 were lost, the first would differ.
Done for both readings (arrived clusters one source; kept apart), and for the share inside 1.5 effective radii, whose weights must add up. Adopts nothing."""
import json, os, sys
import numpy as np
from mfg2_emulate import mass_weights, inside, published_radius as slow
from mfg2_fast import published_radius
HERE = os.path.dirname(os.path.abspath(__file__)); C = os.environ["MFG_CACHE"]; G = {g["id"]: g for g in json.load(open(os.path.join(HERE, "mfg2_sample_blind.json")))["galaxies"]}
def weight(r, wt, g, apart): a = r < 0.05 * g["Re"]; n = max(0.42 * g["NGC"], 3); s = (wt * a).sum() / wt.sum(); return wt if apart or s == 0 else np.where(a, wt * min(1.0, 1 / (n * s)), wt)      # as in mfg2_radii.py
bad = 0
for w in "LEHS":
    for foot in ("canonical", "alt"):
        z = np.load(os.path.join(C, f"orb_{w}_{foot}_base.npz")); R, W = z["R"][0], mass_weights(z["MC"]); k = W > 1e-3; d = {True: 0, False: 0}; py = tot = 0
        for i in range(0, 59, 4):
            g = G[str(z["ids"][i])]
            for j in (1, 2, 3, 4):
                r = R[i, j][k].ravel().astype(float); wt = np.repeat(W[k], R.shape[3]); low = r < 0.02 * g["Re"]
                for apart in d: v = [np.log(published_radius(q, weight(q, wt, g, apart), g["Re"])) for q in (np.where(low, x, r) for x in (0.0, 1e-3, 0.02 * g["Re"]))]; d[apart] = max(d[apart], np.ptp(v))
                q = np.where(low, 0.0, r); py = max(py, abs(np.log(slow(q, weight(q, wt, g, True), g["Re"]) / published_radius(q, weight(q, wt, g, True), g["Re"])))); tot = max(tot, abs(inside(np.array([1e4]), np.sqrt(q ** 2 + 3 * (0.1 * g["Re"]) ** 2), wt)[0] - 1))
        ok = max(d.values()) < 0.03 and py < 1e-3 and tot < 1e-6 and not np.isnan(R).any(); bad += not ok; print(f"{w} {foot}: below 3 pc {np.mean(R < 0.003):.4f} of all end distances, smallest {R.min():.6f} kpc, missing {np.isnan(R).sum()}; largest change of ln radius between 0, 1 pc and 0.02 R_e: one source {d[False]:.4f}, apart {d[True]:.4f}; C against Python with zeros {py:.1e}; all clusters counted to {tot:.0e}: {'PASS' if ok else 'FAIL'}", flush=True)
sys.exit(bad)

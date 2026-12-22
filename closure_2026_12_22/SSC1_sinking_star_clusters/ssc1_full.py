#!/usr/bin/env python3
"""SSC1 direct check: all clusters of one galaxy at once in the live simulation (ssc1_wake.py), against the fast model from the same start with the grid's
softening (0.07 kpc).   python3 -B ssc1_full.py WORLD seed [gyr=10]      kappa = 1/2 FITTED. Adopts nothing."""
import json, os, sys
import numpy as np
from ssc1_fast import Fast, run_c, start, HERE
from ssc1_pool import masses
import ssc1_wake as W
w, seed, gyr = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]) if len(sys.argv) > 3 else 10.0; foot = "canonical"; k = json.load(open(os.path.join(HERE, "ssc1_calibration.json")))[f"{w}_canonical"]
F = Fast(w, foot, k["C"], k["stop"], bsoft=0.07, trunc=True); rng = np.random.default_rng([77, seed]); nc = 36; x, v = start(F, 1.5, 1, 400, rng); ok = np.linalg.norm(x[0], axis=1) < 5.0; x, v = x[:, ok][:, :nc], v[:, ok][:, :nc]; m = masses(nc, rng, 26.5)          # inside the grid
R, nm = W.run(w, foot, 1.0, 1.5, 0.0, gyr, seed=seed, tag=f"_full{seed}", clusters=(x[0], v[0], m)); L = np.array(R["log"]); end = L[-max(3, len(L) // 20):, 3:].mean(0)
fast = []
for i in range(24): X, V, o = run_c(F, x, v, m[None], gyr, dt=0.001 + 1e-6 * i, eps=0.07, keep=50); fast.append(np.linalg.norm(o[-max(3, len(o) // 20):, 0, :, :3], axis=2).mean(0))
fast = np.array(fast); g = [("light", m <= np.median(m)), ("heavy", m > np.median(m)), ("heaviest nine", m >= np.sort(m)[-9])]; r0 = np.linalg.norm(x[0], axis=1)
print(f"{w} seed {seed}, {gyr} Gyr, {R['seconds']:.0f} s, stars' half-mass radius {L[0, 2]:.2f} -> {L[-1, 2]:.2f}: mean radius in kpc, start / live simulation / fast model (spread of 24 runs)")
for n, s in g: print(f"   {n}: {r0[s].mean():.2f} / {end[s].mean():.2f} / {fast[:, s].mean():.2f} +- {fast[:, s].mean(1).std():.2f}")

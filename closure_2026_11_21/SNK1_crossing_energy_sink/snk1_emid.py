#!/usr/bin/env python3
"""SNK1 eps_mid (FROZEN_CRITERIA.md section 2, stage 7): reads ONLY Esink and the run's own M_b (r_ta mass) of the 9.4
eps 0.25 / 0.5 R2 runs at z 0; no D is computed or read. Target 6.75 M_b v_f^2 (middle of ACT2's W_sw 3.3-10.2),
averaged over seeds and footings; piecewise linear through (0, 0); clamp [0.02, 0.9]; 3 decimals.
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, json, math
import numpy as np
from snk1_common import *
E = {}
for e in (0.25, 0.5):
    vals = []
    for s in (0, 8, 19):
        run = loadf(path(9.4, s, "R2", e)); lMb = own_mass(run, 0.0)[0]; Es = run[1]["z0.0"]["Esink"]
        vals.append(float(np.mean([Es / (10 ** lMb * vf2(ft, lMb)) for ft in FOOTS])))
    E[e] = float(np.mean(vals))
xs, ys = [0.0, 0.25, 0.5], [0.0, E[0.25], E[0.5]]; T = 6.75
if T <= ys[1]: em = 0.25 * T / ys[1]
elif T <= ys[2]: em = 0.25 + 0.25 * (T - ys[1]) / (ys[2] - ys[1])
else: em = 0.5 + 0.25 * (T - ys[2]) / (ys[2] - ys[1])
em = round(min(max(em, 0.02), 0.9), 3)
out = dict(E_mean_MbVf2=E, target=T, eps_mid=em, note="energy bookkeeping only; no D read")
print(out); json.dump(out, open(os.path.join(HERE, "snk1_emid.json"), "w"), indent=1)

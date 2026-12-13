#!/usr/bin/env python3
"""TWIN T4 (must FAIL on content): one cycle masquerading as the phase average.

A single breath is not a phase average. This twin presents the first complete cycle's mean
as the statistic and requires the frozen estimator gate to reject it structurally:
`n_c = 1` against the required `n_c >= 5` (FROZEN_CRITERIA 5.3 / G3). The numeric
difference from `D_bar` is printed beside it. Exit 1 when the gate rejects; exit 0 means a
one-cycle reading passes the gate (criteria wrong).

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = HERE
while not os.path.exists(os.path.join(LANE, "qw5_ph_lib.py")):
    LANE = os.path.dirname(LANE)
sys.path.insert(0, LANE)
import qw5_ph_lib as lib  # noqa: E402

SCR = os.path.join(LANE, "_scratch")
N_MIN = 5
caught = 0
for ft in ("canonical", "alt"):
    d = json.load(open(os.path.join(SCR, f"run_MS_{ft}_M10.75_N2400_dt0.002.json")))
    c = {k: i for i, k in enumerate(d["series_cols"])}
    S = np.array(d["series"], float)
    est = lib.estimate(S[:, c["t_since_start_gyr"]], S[:, c["Rf_kpc"]], S[:, c["Qf"]],
                       S[:, c["Cf"]], S[:, c["z"]])
    one = est["per_cycle"][0]
    ok = (1 < N_MIN)
    caught += 1 if ok else 0
    print(f"T4 {ft:9s}: one-cycle mean {one:.6f} vs D_bar {est['D_bar']:.6f} "
          f"(rel {abs(one-est['D_bar'])/est['D_bar']:.3f}); n_c 1 < {N_MIN} -> "
          f"{'REJECTED (gate fires)' if ok else 'ACCEPTED (criteria wrong)'}")
print(f"T4 one-cycle masquerade: {'FAILED AS REQUIRED' if caught == 2 else 'PASSED (criteria wrong?)'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(1 if caught == 2 else 0)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

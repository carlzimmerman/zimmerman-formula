#!/usr/bin/env python3
"""TWIN T3 (must FAIL on content): a pinned phase masquerading as a phase-independent
statistic.

Option (b) of the lane question is a surface pinned to a fixed intrinsic phase. This twin
takes the most favourable pin available — the pericentre of each cycle, where the caustic
is tightest and D is largest — and presents it as the phase-independent statistic. The
gate must catch it: `D_pericentre / D_bar >= 2` on both footings. A pin chooses its answer
out of a phase range that SURFACE measured as a factor ~230; that is why the lane froze the
average and prints the pins beside it instead. Exit 1 when caught; exit 0 means a pin is
indistinguishable from the average (criteria wrong).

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
caught = 0
for ft in ("canonical", "alt"):
    d = json.load(open(os.path.join(SCR, f"run_MS_{ft}_M10.75_N2400_dt0.002.json")))
    c = {k: i for i, k in enumerate(d["series_cols"])}
    S = np.array(d["series"], float)
    est = lib.estimate(S[:, c["t_since_start_gyr"]], S[:, c["Rf_kpc"]], S[:, c["Qf"]],
                       S[:, c["Cf"]], S[:, c["z"]])
    ratio = est["D_pericentre_pin_mean"] / est["D_bar"]
    ok = ratio >= 2.0
    caught += 1 if ok else 0
    print(f"T3 {ft:9s}: pericentre-pinned D {est['D_pericentre_pin_mean']:.6f} (R "
          f"{est['R_pericentre_mean']:.2f} kpc) / D_bar {est['D_bar']:.6f} = {ratio:.2f} "
          f"(apocentre pin {est['D_apocentre_pin_mean']:.6f}) -> {'CAUGHT' if ok else 'NOT CAUGHT'}")
print(f"T3 pinned-phase masquerade: {'FAILED AS REQUIRED' if caught == 2 else 'PASSED (criteria wrong?)'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(1 if caught == 2 else 0)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

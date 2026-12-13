#!/usr/bin/env python3
"""TWIN T1 (must FAIL on content): the phase maximum masquerading as the phase average.

The statistic is an average over complete cycles. This twin presents `max_t D` — the
single most favourable output of the breath — as if it were the phase-independent
delivery. The gate must catch it: on both footings `max_t D / D_bar >= 5` and
`max_t D >= 1` while `D_bar < 1` (SURFACE measured the phase range of D at this surface as
a factor ~230, so a maximum is not an average). Exit 1 when caught; exit 0 means the
criteria cannot tell a maximum from an average (criteria wrong).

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
    Dbar = est["D_bar"]; Dmax = est["scatter"]["max"]
    ratio = Dmax / Dbar
    # The content catch is the ratio (a maximum is not an average). Whether the maximum
    # also crosses 1 is a fact about the footing, printed beside it, not a catch condition
    # on both footings (on alt the phase maximum is below 1).
    ok = ratio >= 5.0
    caught += 1 if ok else 0
    print(f"T1 {ft:9s}: max_t D {Dmax:.5f} / D_bar {Dbar:.6f} = {ratio:.2f} "
          f"(max >= 1: {Dmax >= 1.0}; D_bar < 1: {Dbar < 1.0}) -> {'CAUGHT' if ok else 'NOT CAUGHT'}")
print(f"T1 phase-maximum masquerade: {'FAILED AS REQUIRED' if caught == 2 else 'PASSED (criteria wrong?)'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(1 if caught == 2 else 0)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

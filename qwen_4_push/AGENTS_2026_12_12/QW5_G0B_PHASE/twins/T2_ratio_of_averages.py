#!/usr/bin/env python3
"""TWIN T2 (must FAIL on content): the delivery of the mean masquerading as the mean of the
delivery.

The statistic averages the ratio D = Q/C_law over phase. This twin presents
`<Q>/<C_law>` — the ratio of the phase averages — which is what a reader gets by
averaging the numerator and the denominator separately. The gate must catch it:
`|ratio-of-averages - D_bar| / D_bar >= 0.20` on both footings (the Jensen gap between the
two functionals; C_law varies by orders of magnitude over the breath while Q does not).
Exit 1 when caught; exit 0 means the two functionals coincide here (criteria wrong).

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
    t, Q, C = S[:, c["t_since_start_gyr"]], S[:, c["Qf"]], S[:, c["Cf"]]
    est = lib.estimate(t, S[:, c["Rf_kpc"]], Q, C, S[:, c["z"]])
    qc, cc = [], []
    for (t0, t1) in est["cycles"]:
        mq, _ = lib.trapz_mean(t, Q, t0, t1)
        mc, _ = lib.trapz_mean(t, C, t0, t1)
        if np.isfinite(mq) and np.isfinite(mc) and mc > 0:
            qc.append(mq); cc.append(mc)
    ratio_avg = float(np.mean(qc) / np.mean(cc))
    rel = abs(ratio_avg - est["D_bar"]) / est["D_bar"]
    ok = rel >= 0.20
    caught += 1 if ok else 0
    print(f"T2 {ft:9s}: <Q>/<C_law> = {ratio_avg:.6f} vs D_bar = {est['D_bar']:.6f}; "
          f"rel difference {rel:.3f} -> {'CAUGHT' if ok else 'NOT CAUGHT'}")
print(f"T2 ratio-of-averages masquerade: {'FAILED AS REQUIRED' if caught == 2 else 'PASSED (criteria wrong?)'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(1 if caught == 2 else 0)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

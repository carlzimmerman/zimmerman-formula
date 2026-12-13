#!/usr/bin/env python3
"""CONTROL C1 (must pass): the null arm is the frozen device, column for column.

Reads the lane's B run (canonical, log10 M_b = 10.45, N = 2400, the device's own 0.02 Gyr
cadence) and the committed CSD1 S-cos JSON, and requires all 72 stored columns at every
output to be bit-identical (max relative deviation <= 1e-9; NaN positions equal).
Exit 0 iff so.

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
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
RUNS = os.path.join(REPO, "closure_2026_11_14", "CSD1_charge_delivery_at_the_caustic", "runs")
SCR = os.path.join(LANE, "_scratch")

st = json.load(open(os.path.join(RUNS, "csd1_canonical_M10.45_N2400_A11.3.json")))
a = json.load(open(os.path.join(SCR, "run_B_canonical_M10.45_N2400_dt0.02.json")))
n = len(st["series_cols"])
S = np.array(st["series"], float)
T = np.array(a["series"], float)[:, :n]
eq = bool(np.array_equal(S, T, equal_nan=True))
worst = 0.0
for j in range(n):
    x, y = S[:, j], T[:, j]
    fin = np.isfinite(x) & np.isfinite(y)
    if fin.any():
        worst = max(worst, float(np.max(np.abs(x[fin] - y[fin]) / np.maximum(np.abs(x[fin]), 1e-300))))
    if int(np.sum(np.isfinite(x) != np.isfinite(y))):
        worst = float("inf")
ok = eq and (worst <= 1e-9)
print(f"C1 canonical logM 10.45: {S.shape[0]} rows x {n} columns; bit-identical = {eq}; "
      f"max rel dev = {worst:.3e} -> {'PASS' if ok else 'FAIL'}")
print(f"C1 null reproduction: {'PASS' if ok else 'FAIL'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

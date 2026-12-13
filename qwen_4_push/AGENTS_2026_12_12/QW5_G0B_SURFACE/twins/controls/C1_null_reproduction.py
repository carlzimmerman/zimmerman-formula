#!/usr/bin/env python3
"""CONTROL C1 (must pass): the null arm is the frozen device, column for column.

Copies nothing; reads the lane's B runs and the stored CSD1 S-cos JSONs, and requires all
72 stored columns of all six runs to be bit-identical (max relative deviation <= 1e-6).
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
while not os.path.exists(os.path.join(LANE, "qw5_surf_lib.py")):
    LANE = os.path.dirname(LANE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
RUNS = os.path.join(REPO, "closure_2026_11_14", "CSD1_charge_delivery_at_the_caustic", "runs")
SCR = os.path.join(LANE, "_scratch")

ok, worst = True, 0.0
for ft in ("canonical", "alt"):
    for M in (9.0, 10.45, 11.5):
        st = json.load(open(os.path.join(RUNS, f"csd1_{ft}_M{M:g}_N2400_A11.3.json")))
        a = json.load(open(os.path.join(SCR, f"run_B_{ft}_M{M:g}.json")))
        n = len(st["series_cols"])
        S = np.array(st["series"], float); T = np.array(a["series"], float)[:, :n]
        eq = bool(np.array_equal(S, T, equal_nan=True))
        dm = 0.0
        for j in range(n):
            x, y = S[:, j], T[:, j]
            fin = np.isfinite(x) & np.isfinite(y)
            if fin.any():
                dm = max(dm, float(np.max(np.abs(x[fin] - y[fin]) / np.maximum(np.abs(x[fin]), 1e-300))))
        ok = ok and eq and (dm <= 1e-6)
        worst = max(worst, dm)
        print(f"C1 {ft:9s} logM {M:5.2f}: {n} columns, bit-identical = {eq}, max rel dev = {dm:.3e}")
print(f"C1 null reproduction: worst {worst:.3e}; {'PASS' if ok else 'FAIL'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

#!/usr/bin/env python3
"""CONTROL C1 (must pass): the null arm is the frozen device.

Every one of the 768 = 6 x 128 stored entries (6 S-cos runs, 72 of the stored columns
plus this lane's extension columns are not compared: only the 72 stored ones) must be
reproduced: max relative deviation <= 1e-6, identical NaN positions. Exit 0 iff so.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(os.path.dirname(HERE))
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
RUNS = os.path.join(REPO, "closure_2026_11_14", "CSD1_charge_delivery_at_the_caustic", "runs")

worst, ok = 0.0, True
for ft in ("canonical", "alt"):
    for M in (9.0, 10.45, 11.5):
        st = json.load(open(os.path.join(RUNS, f"csd1_{ft}_M{M:g}_N2400_A11.3.json")))
        p = os.path.join(LANE, "_scratch", f"run_B_{ft}_M{M:g}.json")
        if not os.path.exists(p):
            print(f"C1 {ft} M{M:g}: null run missing -> FAIL")
            ok = False
            continue
        a = json.load(open(p))
        n = len(st["series_cols"])
        S, T = np.array(st["series"], float), np.array(a["series"], float)[:, :n]
        dm = 0.0
        for j in range(n):
            x, y = S[:, j], T[:, j]
            fin = np.isfinite(x) & np.isfinite(y)
            if fin.any():
                dm = max(dm, float(np.max(np.abs(x[fin] - y[fin]) / np.maximum(np.abs(x[fin]), 1e-300))))
            if int(np.sum(np.isfinite(x) != np.isfinite(y))):
                dm = float("inf")
        worst = max(worst, dm)
        ok = ok and dm <= 1e-6
        print(f"C1 {ft:9s} M{M:5.2f}: {n} columns x {S.shape[0]} rows, max rel deviation = {dm:.3e}")
print(f"C1 null-arm reproduction: max rel deviation = {worst:.3e} -> {'PASS' if ok else 'FAIL'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

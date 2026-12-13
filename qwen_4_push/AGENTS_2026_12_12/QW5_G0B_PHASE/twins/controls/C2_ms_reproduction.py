#!/usr/bin/env python3
"""CONTROL C2 (must pass): the MS arm is QW5_G0B_POST's MS arm.

Compares the lane's MS runs against the committed QW5_G0B_POST results: D_ext(z = 0) at
log10 M_b 10.45 and 11.5, both footings, to <= 1e-6 relative. Exit 0 iff all four.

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
PREV = os.path.join(REPO, "qwen_4_push", "AGENTS_2026_12_12", "QW5_G0B_POST", "QW5_G0B_POST_results.json")
SCR = os.path.join(LANE, "_scratch")
prev = json.load(open(PREV))
prow = {(r["arm"], r["footing"], r["logMb"]): r for r in prev["runs"]}

ok = True
for ft in ("canonical", "alt"):
    for M in (10.45, 11.5):
        a = json.load(open(os.path.join(SCR, f"run_MS_{ft}_M{M:g}_N2400_dt0.002.json")))
        c = {k: i for i, k in enumerate(a["series_cols"])}
        S = np.array(a["series"], float)
        De = float(S[-1, c["Dext"]]); Dp = float(prow[("MS", ft, M)]["Dext"])
        rel = abs(De - Dp) / max(abs(Dp), 1e-300)
        okj = rel <= 1e-6
        ok = ok and okj
        print(f"C2 {ft:9s} logM {M:5.2f}: D_ext(z=0) = {De:.9f} vs committed {Dp:.9f}; "
              f"rel {rel:.2e} -> {'PASS' if okj else 'FAIL'}")
print(f"C2 MS-arm reproduction: {'PASS' if ok else 'FAIL'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

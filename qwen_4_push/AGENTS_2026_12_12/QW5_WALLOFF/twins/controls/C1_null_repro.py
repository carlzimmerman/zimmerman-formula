#!/usr/bin/env python3
"""QW5_WALLOFF / twins/controls/C1_null_repro.py

Control C1: the lane's engine is the frozen device.
The null arm (`B`) is rerun for both footings at log M_b = 9 and compared, column by
column and row by row, with the stored QW5_G0B_POST B runs (read-only). NaN positions
must agree; the maximum relative deviation must be <= 1e-6 (expected 0.0).

    python3 -B twins/controls/C1_null_repro.py

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import math
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.abspath(os.path.join(HERE, "..", ".."))
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
POST = os.path.join(REPO, "qwen_4_push", "AGENTS_2026_12_12", "QW5_G0B_POST", "_scratch")
sys.path.insert(0, LANE)
import qw5_wa_engine as E  # noqa: E402

TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never\n"
               "pooled; adopts nothing; changes no gate word.")


def P(*x):
    print(" ".join(str(y) for y in x), flush=True)


OK = True
for ft in ("canonical", "alt"):
    E.build("B", ft, 9.0)
    ours = json.load(open(os.path.join(LANE, "_scratch", f"run_B_{ft}_M9.json")))
    ref = json.load(open(os.path.join(POST, f"run_B_{ft}_M9.json")))
    same_cols = ours["series_cols"] == ref["series_cols"]
    A = np.array(ours["series"], float)
    B = np.array(ref["series"], float)
    same_shape = A.shape == B.shape
    dev = 0.0
    nan_mismatch = 0
    if same_cols and same_shape:
        ma, mb = np.isnan(A), np.isnan(B)
        nan_mismatch = int(np.sum(ma != mb))
        fin = ~(ma | mb)
        den = np.maximum(np.abs(B[fin]), 1e-300)
        dev = float(np.max(np.abs(A[fin] - B[fin]) / den)) if fin.any() else 0.0
    ok = same_cols and same_shape and nan_mismatch == 0 and dev <= 1e-6
    OK &= ok
    P(f"[C1 {ft}] rows {A.shape[0]} x cols {A.shape[1]}; columns identical {same_cols}; "
      f"NaN positions mismatch {nan_mismatch}; max rel deviation {dev:.3e} (threshold 1e-6)")
    P(f"  {'PASS' if ok else 'FAIL'}")

P(f"C1 ALL PASS = {bool(OK)}")
P(TERMINATION)
sys.exit(0 if OK else 1)

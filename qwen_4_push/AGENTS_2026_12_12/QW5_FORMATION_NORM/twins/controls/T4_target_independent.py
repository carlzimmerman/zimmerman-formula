#!/usr/bin/env python3
"""CONTROL T4 (must PASS): a derived number is target-independent."""
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))

import norm_core as nc  # noqa: E402

# the measured delivered fraction of the cosmic share (QW4_G0B_FLUX, via A3)
derived = 0.14206715526802216
fn = lambda t: derived                   # noqa: E731  no target enters
tr = nc.target_tracking(fn, (nc.SHARE, nc.SHARE * 1.1))
print(f"T4 control target-tracking: {tr}")
assert tr["independent_of_target"], f"CONTROL T4 FAILED: {tr}"
print("CONTROL T4 PASS: the derived number does not move with the target")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.

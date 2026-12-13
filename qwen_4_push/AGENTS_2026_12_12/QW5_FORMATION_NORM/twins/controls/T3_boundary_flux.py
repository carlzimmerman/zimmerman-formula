#!/usr/bin/env python3
"""CONTROL T3 (must PASS): the moving-boundary flux carries the delivery."""
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))

import norm_core as nc  # noqa: E402

p = nc.published_ledger()
led = p["runs"]["R1"]
lam = led["lam_max"]
# the divergence theorem: interior source (0) + boundary flux (-lam) = -lam
predicted = 0.0 + (-lam)
measured = led["dQ_net"]
print(f"T3 control predicted={predicted}, measured dQ_net={measured}")
assert abs(predicted - measured) <= 1e-12, f"CONTROL T3 FAILED: {predicted} vs {measured}"
print("CONTROL T3 PASS: the moving-boundary flux reproduces the measured delivery")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.

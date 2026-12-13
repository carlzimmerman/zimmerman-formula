#!/usr/bin/env python3
"""CONTROL T2 (must PASS): the phantom is counted once."""
import json
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))

import norm_core as nc  # noqa: E402

p = nc.published_ledger()
led = p["runs"]["R1"]
lam = led["lam_max"]
booked = -1.0 * lam                      # counted once
residual = led["dQ_net"] - booked
print(f"T2 control R1 dQ_net={led['dQ_net']}, booked={booked}, residual={residual}")
assert residual == 0, f"CONTROL T2 FAILED: residual {residual}"
print("CONTROL T2 PASS: the phantom is counted once and the ledger closes")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.

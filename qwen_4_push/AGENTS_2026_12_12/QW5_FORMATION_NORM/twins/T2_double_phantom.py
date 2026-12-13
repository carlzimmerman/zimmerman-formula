#!/usr/bin/env python3
"""TWIN T2 (must FAIL on content): double-counts the phantom in the ledger.

The stored delivered charge at x_ta is -lam_max (QW5_FORMATION_CONT). Booking it
twice gives -2 lam_max and leaves a residual of +lam_max.
"""
import json
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import norm_core as nc  # noqa: E402

p = nc.published_ledger()
led = p["runs"]["R1"]
lam = led["lam_max"]
booked = -2.0 * lam                      # the mutation: phantom double-counted
residual = led["dQ_net"] - booked
print(f"T2 R1 dQ_net={led['dQ_net']}, booked={booked}, residual={residual}")
assert residual == 0, ("TWIN T2 CLAIM FALSE: double-counting the phantom leaves "
                       f"residual {residual:+.1f}, not 0")
print("TWIN T2 unexpectedly PASSED")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.

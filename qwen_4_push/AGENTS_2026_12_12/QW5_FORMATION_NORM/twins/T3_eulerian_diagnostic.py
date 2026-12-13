#!/usr/bin/env python3
"""TWIN T3 (must FAIL on content): the Eulerian diagnostic with no boundary flux.

Rule 2 makes the interior source S = 0, so an Eulerian interior integral predicts
no charge delivery through x_ta; the stored signed-delivery ledger measures the
whole charge crossing outward (dQ_net = -lam_max). The twin claims equality.
"""
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import norm_core as nc  # noqa: E402

p = nc.published_ledger()
led = p["runs"]["R1"]
predicted = 0.0                          # the mutation: interior source only, S = 0
measured = led["dQ_net"]
print(f"T3 Eulerian-interior prediction={predicted}, measured dQ_net={measured}")
assert abs(predicted - measured) <= 1e-12, ("TWIN T3 CLAIM FALSE: the Eulerian "
                                            "interior integral predicts 0 delivery, "
                                            f"the ledger measures {measured}")
print("TWIN T3 unexpectedly PASSED")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.

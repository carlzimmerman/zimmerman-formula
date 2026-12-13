#!/usr/bin/env python3
"""TWIN T4 (must FAIL on content): the fitted-value masquerade.

A formula that reads the fitted target and returns it is not a derivation: move
the target and the output moves. The anti-fit rule rejects it.
"""
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import norm_core as nc  # noqa: E402

masq = lambda t: t                        # noqa: E731  the mutation: return the target
tr = nc.target_tracking(masq, (nc.SHARE, nc.SHARE * 1.1))
print(f"T4 masquerade target-tracking: {tr}")
assert tr["independent_of_target"], ("TWIN T4 CLAIM FALSE: the masquerade output "
                                     f"moves with the target (max move {tr['max_move']:.4f})")
print("TWIN T4 unexpectedly PASSED")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.

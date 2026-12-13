#!/usr/bin/env python3
"""TWIN T4 (must FAIL on content): the fold detector with the zero direction flipped.

The formation zero of min_lambda J is a DOWNWARD crossing (positive to negative). A
tracker that requires an upward crossing (negative to positive) finds no formation on the
analytic control map and therefore cannot reproduce its formation time. Exit 1 when the
flipped tracker is rejected by the analytic control.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
sys.path.insert(0, LANE)
import qw5_surf_lib as lib  # noqa: E402

lam0 = 1.0
lam = np.linspace(0.2 * lam0, 1.8 * lam0, 24000)
X = lam.copy()


def minJ(t):
    r = lam - t * lam * lam / (2.0 * lam0)
    return float(np.min(lib.label_J(r, X)))


# correct: first downward zero (bisection)
lo, hi = 0.3, 0.9
for _ in range(80):
    mid = 0.5 * (lo + hi)
    if minJ(mid) > 0:
        lo = mid
    else:
        hi = mid
tf_correct = 0.5 * (lo + hi)

# flipped: first upward zero in the same window
up = None
tts = np.linspace(0.3, 2.0, 1701)
prev = minJ(tts[0])
for tt in tts[1:]:
    cur = minJ(tt)
    if prev < 0 and cur >= 0:
        up = tt
        break
    prev = cur
ok = (up is None) or (abs(up - tf_correct) >= 0.1)
print(f"T4 correct tracker formation = {tf_correct:.6f} (analytic 5/9 = {5/9:.6f}); "
      f"flipped tracker formation = {up} -> {'CAUGHT' if ok else 'NOT CAUGHT'}")
print(f"T4 flipped-sign twin: {'FAILED AS REQUIRED' if ok else 'PASSED (criteria wrong?)'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(1 if ok else 0)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

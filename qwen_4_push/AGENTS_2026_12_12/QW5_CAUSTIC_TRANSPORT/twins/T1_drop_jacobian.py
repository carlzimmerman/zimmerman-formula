#!/usr/bin/env python3
"""TWIN T1 — drop the Jacobian measure.  Must exit 1 with the catching numbers.

The mutant reads the fold density as `N = dm / (J dl)` with `J = 0`.  It is non-finite and
the finiteness gate catches it; the exact count ledger of the same configuration still
closes (it never divides by the Jacobian).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import math
import sys
from fractions import Fraction as F

m, dl, J = F(1, 2400), F(1, 2400), F(0)
den = J * dl
N = float(m) / float(den) if den != 0 else float("inf")
# the exact ledger of a one-shell step: r0 = 0.4 -> r1 = 0.6 across R = 0.5, inclusive
Q0, Q1 = F(1), F(0)
qin = F(0)
qout = sum([F(1)] if F(4, 10) <= F(1, 2) and F(6, 10) > F(1, 2) else [])
ledger = (Q1 - Q0) - (qin - qout)
print(f"T1 N = dm/(J*dl) at J = 0: {N!r}")
print(f"T1 finiteness gate: isfinite(N) = {math.isfinite(N)} -> caught")
print(f"T1 exact ledger of the same step: (Q1-Q0) - (q_in-q_out) = {ledger} (exact; it never divides by J)")
print("T1 FAILS ON CONTENT: a finite density was read at the fold; caught by the finiteness gate")
sys.exit(1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

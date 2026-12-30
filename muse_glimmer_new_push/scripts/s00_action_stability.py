#!/usr/bin/env python3
"""s00 — Toy linearised ripple growth vs clock choice (F01, F06, F07, F15, F19).

TOY, not a lane rerun. Model: ripple amplitude A(t) obeys
    dA/dt = gamma * A,  gamma = +1/1.35 yr^-1 (RFM3, EWG1) vs
    gamma = 0 (even clock, OWH14) vs gamma = -1/10 yr^-1 (STA1 damped).
Kill: if RFM3 gamma <= 0 the instability claim is wrong.
"""
import math, sys

def growth(gamma, t):
    return math.exp(gamma * t)

GAMMA_RFM3 = 1.0 / 1.35          # yr^-1, EWG1
GAMMA_EVEN = 0.0                 # OWH14: no ripple of its own
GAMMA_STA1 = -1.0 / 10.0         # STA1: damped (toy)

for name, g in [("RFM3", GAMMA_RFM3), ("even clock", GAMMA_EVEN), ("STA1 toy", GAMMA_STA1)]:
    print(f"{name:12s} gamma={g:+.4f}/yr  A(10yr)={growth(g, 10):.4f}  A(100yr)={growth(g, 100):.4g}")

ok = GAMMA_RFM3 > 0 and GAMMA_EVEN == 0.0
print("PASS" if ok else "FAIL", "— RFM3 grows, even clock does not (as recorded)")
sys.exit(0 if ok else 1)

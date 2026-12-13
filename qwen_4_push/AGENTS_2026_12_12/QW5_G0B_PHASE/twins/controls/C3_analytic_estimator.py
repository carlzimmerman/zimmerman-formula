#!/usr/bin/env python3
"""CONTROL C3 (must pass): the phase-average estimator on known answers.

Three synthetic series, all on the lane's own cadence (0.002 Gyr) and its own period
(0.2 Gyr, the measured oscillation), with R = 10 + 5 sin(2 pi t / P) so the level crossings
are the exact period boundaries (median R = 10). On a 3.0 Gyr grid the crossings inside
(0, 3) are at t = 0.2 k for k = 1..14, so the exact number of complete cycles is 13:

  (A) a sinusoid   D = 1 + 1e-3 sin(2 pi t / P), exact cycle mean 1;
  (B) a two-state switch   D = 1 + 1e-4 [s >= 0.3], exact mean 1 + 0.7e-4 (the step's own
      trapezoid error at this cadence is (D2-D1) h / (2 P) = 5e-7, inside the tolerance);
  (C) an asymmetric piecewise-linear wave with knots at samples, exact mean 1 + 9e-5
      (integrated exactly by the trapezoid: piecewise linear, knots at samples).

The estimator (qw5_ph_lib.estimate, the same code path as the lane) must recover each
exact cycle mean to <= 1e-6 relative and find the exact cycle count 13 in every case.
Exit 0 iff so.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = HERE
while not os.path.exists(os.path.join(LANE, "qw5_ph_lib.py")):
    LANE = os.path.dirname(LANE)
sys.path.insert(0, LANE)
import qw5_ph_lib as lib  # noqa: E402

P = 0.2
T_END = 3.0
t = np.linspace(0.0, T_END, 1501)          # exact 0.002 Gyr spacing
z = 0.55 - (t / T_END) * 0.35              # monotone 0.55 -> 0.20 (the frozen window)
R = 10.0 + 5.0 * np.sin(2 * np.pi * t / P)
s = np.mod(t, P) / P
w = np.interp(s, [0.0, 0.3, 0.6, 1.0], [0.0, 1.0, -0.6, 0.0])
NC_EXACT = 13                              # crossings at 0.2 k, k = 1..14; pairs = 13
cases = [
    ("A sinusoid", 1.0 + 1e-3 * np.sin(2 * np.pi * t / P), 1.0),
    ("B two-state switch", 1.0 + 1e-4 * (s >= 0.3), 1.0 + 0.7e-4),
    ("C asymmetric piecewise-linear", 1.0 + 1e-3 * w, 1.0 + 1e-3 * 0.09),
]
ok = True
for name, D, exact in cases:
    C = np.ones_like(D)
    est = lib.estimate(t, R, D * C, C, z)
    got = est["D_bar"]; rel = abs(got - exact) / abs(exact)
    okj = (rel <= 1e-6) and (est["n_c"] == NC_EXACT)
    ok = ok and okj
    print(f"C3 {name:30s}: D_bar = {got:.12f}; exact {exact:.12f}; rel {rel:.2e}; "
          f"n_c {est['n_c']} (exact {NC_EXACT}) -> {'PASS' if okj else 'FAIL'}")
print(f"C3 analytic phase-average estimator: {'PASS' if ok else 'FAIL'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

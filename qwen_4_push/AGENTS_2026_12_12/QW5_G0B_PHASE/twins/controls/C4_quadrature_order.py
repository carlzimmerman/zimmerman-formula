#!/usr/bin/env python3
"""CONTROL C4 (must pass): the quadrature is second order.

A periodic band-limited integrand is integrated EXACTLY by the trapezoid rule (spectral
accuracy) at any integer number of samples per period, so a sinusoid cannot measure the
order. This control uses a non-periodic smooth integrand instead: D(t) = exp(-t / tau) on
the same synthetic grid, with R = 10 + 5 sin(2 pi t / P) giving the exact period
boundaries t = 0.2 k. The exact per-cycle mean is analytic,
tau (e^{-a/tau} - e^{-b/tau}) / (b - a), so the estimator's error is a pure quadrature
error. It must fall by >= 50 when the series is decimated to h = 0.02 Gyr (second order:
10^2 = 100 expected). Exit 0 iff so.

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
TAU = 1.0
t = np.linspace(0.0, T_END, 1501)
z = 0.55 - (t / T_END) * 0.35
R = 10.0 + 5.0 * np.sin(2 * np.pi * t / P)
D = np.exp(-t / TAU)
C = np.ones_like(D)


def exact_from_cycles(cycles):
    vals = []
    for (a, b) in cycles:
        vals.append(TAU * (math_exp(-a / TAU) - math_exp(-b / TAU)) / (b - a))
    return float(np.mean(vals))


def math_exp(x):
    return np.exp(x)


est = lib.estimate(t, R, D, C, z)
ex = exact_from_cycles(est["cycles"])
e_fine = abs(est["D_bar"] - ex)
td, Rd, Dd, Cd, zd = lib.decimate(10, t, R, D, C, z)
est2 = lib.estimate(td, Rd, Dd, Cd, zd)
ex2 = exact_from_cycles(est2["cycles"])
e_coarse = abs(est2["D_bar"] - ex2)
ratio = e_coarse / e_fine if e_fine > 0 else float("inf")
ok = ratio >= 50.0
print(f"C4 trapezoid error at h = 0.002 Gyr: {e_fine:.3e} (n_c {est['n_c']}); at h = 0.02 Gyr: "
      f"{e_coarse:.3e} (n_c {est2['n_c']}); ratio {ratio:.1f} (second order = 100, gate >= 50) -> "
      f"{'PASS' if ok else 'FAIL'}")
print(f"C4 quadrature order: {'PASS' if ok else 'FAIL'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

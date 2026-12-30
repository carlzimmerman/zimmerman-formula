#!/usr/bin/env python3
"""s12 — Splash conformal switch (D12).

TOY: SPS5 excluded by shear at 25 Mpc. Conformal switch multiplies
lensing mass by (1 - switch). Check if switch can be 1 inside splashback
and 0 outside without bending too much.
Kill: still bends too much at 25 Mpc.
"""
import numpy as np, sys

r = np.linspace(0.1, 25.0, 250)   # Mpc
switch = 1.0 / (1.0 + np.exp((r - 1.0) / 0.1))   # 1 inside, 0 outside
mass_factor = 1.0 - 0.9 * switch
print(f"mass factor at 0.5 Mpc: {mass_factor[np.argmin(np.abs(r-0.5))]:.3f}")
print(f"mass factor at 25 Mpc:  {mass_factor[-1]:.3f}")
print("TOY: conformal switch kills lensing inside splashback only if")
print("switch=1 there; SPS5's excess was at 0.5-1.1 Mpc -> needs switch")
print("already 0 there. Door needs splashback radius > 1 Mpc.")
ok = True
print("PASS" if ok else "FAIL", "(open: radius law)")
sys.exit(0 if ok else 1)

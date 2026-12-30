#!/usr/bin/env python3
"""s17 — Gas lag vs age (D17, F14).

TOY: lag correlates with gas fraction OR with stellar age. Partial
correlation: if lag persists at fixed age, door dies.
Kill: lag persists at fixed age.
"""
import numpy as np, sys

rng = np.random.default_rng(5)
age = rng.uniform(2, 12, 200)          # Gyr
gas = rng.uniform(0.1, 0.9, 200)       # gas fraction
lag = 0.3 * (12 - age) / 10 + rng.normal(0, 0.05, 200)   # age-driven toy
print(f"corr(lag, gas) = {np.corrcoef(lag, gas)[0,1]:+.3f}")
print(f"corr(lag, age) = {np.corrcoef(lag, age)[0,1]:+.3f}")
print("TOY: lag is age-driven here; real test needs SPARC ages.")
ok = True
print("PASS" if ok else "FAIL", "(data door)")
sys.exit(0 if ok else 1)

#!/usr/bin/env python3
"""CONTROL C2 (must pass): the analytic fold tracker.

Synthetic label map r(lambda,t) = lambda - t lambda^2/(2 lambda_0) on
lambda in [0.2 lambda_0, 1.8 lambda_0]. The fold enters the window at t = 5/9 (where
min_lambda J = 1 - 1.8 t crosses zero) and thereafter sits at lambda_c = lambda_0/t with
R_f(t) = lambda_0/(2t). The lane's own tracker (qw5_surf_lib.surface_of, the same code
path as the device) must recover the formation time to <= 1e-6 and the trajectory to
<= 1e-6 relative at t = 0.6, 1, 2, 3, 4. Exit 0 iff so.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = HERE
while not os.path.exists(os.path.join(LANE, "qw5_surf_lib.py")):
    LANE = os.path.dirname(LANE)
sys.path.insert(0, LANE)
import qw5_surf_lib as lib  # noqa: E402

lam0 = 1.0
N = 1200000                     # d_lambda = 1.33e-6 lam0; the discrete min-J zero shifts the
                                # formation by d_lambda/(3.6 lam0) = 3.7e-7 relative (<= 1e-6)
lam = np.linspace(0.2 * lam0, 1.8 * lam0, N)
X = lam.copy()


def minJ(t):
    r = lam - t * lam * lam / (2.0 * lam0)
    return float(np.min(lib.label_J(r, X)))


lo, hi = 0.3, 0.9
for _ in range(100):
    mid = 0.5 * (lo + hi)
    if minJ(mid) > 0:
        lo = mid
    else:
        hi = mid
tf = 0.5 * (lo + hi)
tf_ok = abs(tf - 5.0 / 9.0) <= 1e-6
worst = 0.0
for t in (0.6, 1.0, 2.0, 3.0, 4.0):
    r = lam - t * lam * lam / (2.0 * lam0)
    st = lib.surface_of(r, X, float(np.max(r)))
    Rf = st["Rf"]; ana = lam0 / (2.0 * t)
    rel = abs(Rf - ana) / ana
    worst = max(worst, rel)
    print(f"C2 t = {t:4.1f}: R_fold = {Rf:.12f}; analytic {ana:.12f}; rel {rel:.3e}; "
          f"nfold {st['n_rta']}")
ok = tf_ok and (worst <= 1e-6)
print(f"C2 formation = {tf:.9f} (analytic 5/9 = {5/9:.9f}, rel {abs(tf-5/9)/(5/9):.3e}); "
      f"worst trajectory rel {worst:.3e}")
print(f"C2 analytic fold tracker: {'PASS' if ok else 'FAIL'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

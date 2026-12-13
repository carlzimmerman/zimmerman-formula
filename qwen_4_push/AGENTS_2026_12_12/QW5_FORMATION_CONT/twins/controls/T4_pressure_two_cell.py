"""CONTROL T4 (must PASS): the pressure force is nonzero on a non-uniform state and
matches the exact two-cell form of -(1/rho)dp/dx for p = (Gamma-1) rho, including the
vacuum free-surface values."""
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))

import numpy as np  # noqa: E402
import qw5_cont_core as qc  # noqa: E402

s = np.linspace(0.0, 1.0, 241)
X = 1.0 + 7.0 * s ** 0.5
cs2 = 1e-3
ap = qc.pressure_accel(X, cs2)
# independent analytic evaluation of the same two-cell form
X = np.asarray(X, float)
rho = 1.0 / (X[1:] ** 3 - X[:-1] ** 3)
xhat = 0.5 * (X[:-1] + X[1:])
ref = np.zeros(len(X))
ref[1:-1] = -2.0 * cs2 * (rho[1:] - rho[:-1]) / (rho[1:] + rho[:-1]) / (xhat[1:] - xhat[:-1])
ref[0] = -2.0 * cs2 / (X[1] - X[0])
ref[-1] = +2.0 * cs2 / (X[-1] - X[-2])
err = float(np.max(np.abs(ap - ref)))
print(f"max|a_p|={np.max(np.abs(ap)):.3e}; independent-form max deviation={err:.3e}")
assert float(np.max(np.abs(ap))) > 0.0, "CONTROL T4 FAILED: the pressure force is zero"
assert err < 1e-15, f"CONTROL T4 FAILED: two evaluations differ ({err:.3e})"
assert ap[0] < 0.0 and ap[-1] > 0.0, "CONTROL T4 FAILED: free-surface signs are wrong"
print("CONTROL T4 PASS: nonzero force, exact two-cell form, correct free-surface signs")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.

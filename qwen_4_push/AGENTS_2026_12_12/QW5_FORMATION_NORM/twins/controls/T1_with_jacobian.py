#!/usr/bin/env python3
"""CONTROL T1 (must PASS): the comoving density with the Jacobian is transported."""
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))

import sympy as sp  # noqa: E402

tau, lam = sp.symbols("tau lambda", real=True)
X = sp.Function("X")(tau, lam)
c = sp.Function("c")(lam)
Xt = sp.diff(X, tau)
Xl = sp.diff(X, lam)
rho = c / (4 * sp.pi * X ** 2 * Xl)
res = sp.simplify(sp.diff(rho, tau) + rho * (2 * Xt / X + sp.diff(Xl, tau) / Xl))
print(f"T1 control residual with the Jacobian: {res}")
assert res == 0, f"CONTROL T1 FAILED: residual {res}"
print("CONTROL T1 PASS: rho = c/(4 pi X^2 X_lambda) is transported")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.

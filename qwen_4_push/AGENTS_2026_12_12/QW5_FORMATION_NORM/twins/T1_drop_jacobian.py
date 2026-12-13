#!/usr/bin/env python3
"""TWIN T1 (must FAIL on content): drops the charge-label Jacobian.

Claims the comoving density rho = c/(4 pi X^2) (no X_lambda) is transported.
The claim is false: the Lagrangian continuity residual is c X_{tau lambda} /
(4 pi X^2 X_lambda), not zero.
"""
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import sympy as sp  # noqa: E402

tau, lam = sp.symbols("tau lambda", real=True)
X = sp.Function("X")(tau, lam)
c = sp.Function("c")(lam)
Xt = sp.diff(X, tau)
Xl = sp.diff(X, lam)
rho_bad = c / (4 * sp.pi * X ** 2)          # the mutation: no X_lambda
res = sp.simplify(sp.diff(rho_bad, tau) + rho_bad * (2 * Xt / X + sp.diff(Xl, tau) / Xl))
print(f"T1 residual with the Jacobian dropped: {res}")
assert res == 0, ("TWIN T1 CLAIM FALSE: rho = c/(4 pi X^2) is NOT transported; "
                  f"the residual is {res}")
print("TWIN T1 unexpectedly PASSED")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.

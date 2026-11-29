"""Bounded checks for the claims and non-claims in CLOSURE_AUDIT.txt.

Run from the repository root: python3 reviews/claude_closure_review_2026_11_29/check_closure.py
No input or historical output is modified. Exact identities use SymPy; only
the 24 recorded TDK1 cells use floating arithmetic (bisection and substitution).
"""
import json
import math
import runpy
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]

runpy.run_path(str(HERE / "check_parameter_freedom.py"))
runpy.run_path(str(HERE / "check_aek1_principal.py"))

Q, mu, K, p, a0 = sp.symbols("Q mu K p a0", positive=True)
L = mu**2 * (Q - 1)**2 / (2*K)
rho = Q*sp.diff(L, Q)-L
cs2 = sp.diff(L, Q)/(Q*sp.diff(L, Q, 2))
ratio = sp.factor(K*rho/cs2/mu**2)
assert sp.simplify(ratio-Q*(Q+1)/2) == 0
assert sp.limit(ratio, Q, 1) == 1
assert ratio.subs(Q, sp.Rational(1000001, 1000000)) != 1
print("Jeans exact ratio:", ratio, "; cold limit:", sp.limit(ratio, Q, 1))
W = a0**2/K*(-p/a0-sp.log(1-p/a0))
w2 = sp.diff(W, p, 2).subs(p, 0)
w3 = sp.diff(W, p, 3).subs(p, 0)
assert sp.simplify(w2-1/K) == 0
assert sp.simplify(w3-2/(K*a0)) == 0
print("One-sided radial susceptibility:", w2, w3)

source = ROOT / "closure_2026_11_24/TDK1_tidal_keyed_stiffness/tdk1_numbers.json"
rows = json.loads(source.read_text())["T3"]
def demand(x):
    return (math.sqrt(1+4*x*x)-1)/2

count = 0
for footing, cells in rows.items():
    required, retentions, residuals = [], [], []
    for label, cell in cells.items():
        x0, s0 = cell["x_ta"], cell["X_s"]
        assert abs(demand(x0)-cell["C_req_to_min_rW_rta"]) < 1e-8
        rhs = x0*x0/s0**(2/3)
        lo, hi = 0.0, max(1.0, rhs**0.25)
        assert lo**4+lo <= rhs and hi**4+hi >= rhs
        for _ in range(100):
            mid = (lo+hi)/2
            if mid**4+mid < rhs:
                lo = mid
            else:
                hi = mid
        supply = ((lo+hi)/2)**3
        x = x0*(supply/s0)**(1/3)
        residual = abs(demand(x)-supply)
        assert residual < 1e-9
        assert supply > s0
        required.append(supply)
        retentions.append(5.41/supply)
        residuals.append(residual)
        count += 1
    print(footing, json.dumps({"cells":len(cells),
        "required_supply_range":[min(required),max(required)],
        "Fb_over_Fc_range":[min(retentions),max(retentions)],
        "max_original_equation_residual":max(residuals)}, sort_keys=True))
assert count == 24
print("CHECKS PASSED within the stated reductions; no full theory constructed.")

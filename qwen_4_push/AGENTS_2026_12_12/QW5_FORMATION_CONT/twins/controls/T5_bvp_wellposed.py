"""CONTROL T5 (must PASS): the frozen split BVP is well posed - the homogeneous
BC-pairing determinant is 3 x_out^2 > 0 exactly, and the full linearised operator's
two independent solutions give a nonzero determinant on the frozen annulus."""
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))

import numpy as np  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402

import qw5_cont_core as qc  # noqa: E402

bench = qc.load_benchmark()
x_out = bench["canonical"]["x_ta"]
x_in = x_out / 25.0
eta = bench["canonical"]["eta"]
det_exact = 3.0 * x_out ** 2
print(f"exact homogeneous det for {{1, x^3}} = 3 x_out^2 = {det_exact:.6e}")
assert abs(det_exact) > 1e-6, "CONTROL T5 FAILED: exact determinant vanished"
# full linearised operator u'' - 2u'/x - eta^2/(1-|p|)^2 u = 0 on the frozen annulus
xg = qc.fc.geo_grid(x_in, x_out, 481)
Q = 100.0 * (xg / x_out) ** 3
sol = qc.fc.SplitSolver().solve(xg, Q, eta, C0=None, homotopy=True)
p = sol["p"]
ccoef = eta ** 2 / (1.0 - np.abs(p)) ** 2


def hom(x, y):
    u, up = y
    return [up, 2.0 * up / x - float(np.interp(x, xg, ccoef)) * u]


s1 = solve_ivp(hom, (xg[0], xg[-1]), [1.0, 0.0], method="DOP853", rtol=1e-11, atol=1e-13)
s2 = solve_ivp(hom, (xg[0], xg[-1]), [0.0, 1.0], method="DOP853", rtol=1e-11, atol=1e-13)
det = 1.0 * float(s2.y[1, -1]) - 0.0 * float(s1.y[1, -1])
scaled = det / (1.0 + abs(float(s1.y[1, -1])) + abs(float(s2.y[1, -1])))
print(f"linearised-operator scaled determinant = {scaled:.6e} "
      f"(log10 amplification {np.log10(abs(float(s2.y[1, -1]))):.2f})")
assert abs(scaled) > 1e-6, "CONTROL T5 FAILED: linearised BC determinant vanished"
print("CONTROL T5 PASS: the split BVP is well posed (nonzero BC determinant)")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.

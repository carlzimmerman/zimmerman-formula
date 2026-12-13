"""TWIN T5 (must FAIL on content): claims the frozen split BVP is degenerate - the
boundary-condition pairing determinant of the homogeneous problem vanishes, so the
solution would not be unique. For {1, x^3} with C(x_in)=0 and C_x(x_out)=0 the
determinant is 3 x_out^2 > 0, so the claim is false."""
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import numpy as np  # noqa: E402
import qw5_cont_core as qc  # noqa: E402

bench = qc.load_benchmark()
x_in = bench["canonical"]["x_ta"] / 25.0
x_out = bench["canonical"]["x_ta"]
# homogeneous pair u1 = 1, u2 = x^3; BC matrix rows: [C(x_in) = 0], [C_x(x_out) = 0]
det = 1.0 * (3.0 * x_out ** 2) - (x_in ** 3) * 0.0
print(f"x_in={x_in:.4f} x_out={x_out:.4f} det={det:.6e} (3 x_out^2)")
assert abs(det) < 1e-12, (f"TWIN T5 CLAIM FALSE: the BC-pairing determinant is {det:.3e} != 0, "
                          "so the linear BVP is uniquely solvable (well-posed)")
print("TWIN T5 unexpectedly PASSED")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.

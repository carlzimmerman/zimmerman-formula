"""TWIN T4 (must FAIL on content): claims the comoving-fluid pressure force vanishes
identically, even at c_s2 = 1e-3 on a non-uniform density. It does not."""
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import numpy as np  # noqa: E402
import qw5_cont_core as qc  # noqa: E402

s = np.linspace(0.0, 1.0, 241)
X = 1.0 + 7.0 * s ** 0.5        # density increasing outward
ap = qc.pressure_accel(X, 1e-3)
print(f"max|a_p|={np.max(np.abs(ap)):.3e}")
assert float(np.max(np.abs(ap))) == 0.0, (
    f"TWIN T4 CLAIM FALSE: the pressure force is not identically zero "
    f"(max|a_p|={np.max(np.abs(ap)):.3e})")
print("TWIN T4 unexpectedly PASSED")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.

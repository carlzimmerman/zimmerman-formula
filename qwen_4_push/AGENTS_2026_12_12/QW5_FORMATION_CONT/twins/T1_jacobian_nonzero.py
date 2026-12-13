"""TWIN T1 (must FAIL on content): claims the charge-label Jacobian is nonzero at the
frozen R1 stop. The frozen stop is defined by dX <= 0 for the innermost pair, so the
claim is false and the assertion fires."""
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import numpy as np  # noqa: E402
import qw5_cont_core as qc  # noqa: E402

bench = qc.load_benchmark()
eng, stop, R0 = qc.run_audited(dict(family="E1", footing="canonical", lam_max=100.0), bench)
d = np.diff(eng.X)
jmin = float(np.min(d) / eng.dlam)
print(f"R1 stop {stop['condition']} at tau={stop['tau']:.4f}; J_min={jmin:+.3e}")
assert abs(jmin) > 1e-9, ("TWIN T1 CLAIM FALSE: the label-map Jacobian is NOT bounded away "
                          f"from zero at the stop (J_min={jmin:+.3e})")
print("TWIN T1 unexpectedly PASSED")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.

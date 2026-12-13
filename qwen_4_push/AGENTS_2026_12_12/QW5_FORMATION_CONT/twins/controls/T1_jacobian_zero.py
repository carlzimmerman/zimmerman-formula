"""CONTROL T1 (must PASS): the label-map Jacobian is zero at the frozen R1 stop."""
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))

import numpy as np  # noqa: E402
import qw5_cont_core as qc  # noqa: E402

bench = qc.load_benchmark()
eng, stop, R0 = qc.run_audited(dict(family="E1", footing="canonical", lam_max=100.0), bench)
d = np.diff(eng.X)
jmin = float(np.min(d) / eng.dlam)
print(f"R1 stop {stop['condition']} at tau={stop['tau']:.4f}; J_min={jmin:+.3e}")
assert abs(jmin) <= 1e-9, f"CONTROL T1 FAILED: J_min={jmin:+.3e} is not at the degeneracy"
assert stop["condition"] == "SHELL_CROSSING"
print("CONTROL T1 PASS: the Jacobian of the charge-label map reaches zero at the stop")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.

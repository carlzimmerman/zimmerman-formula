"""CONTROL T2 (must PASS): at the frozen stop the single-stream map is not injective,
and the multi-stream (CIC) enclosed charge still sums to the total charge exactly."""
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
print(f"R1 stop at tau={stop['tau']:.4f}; min dX={d.min():+.3e}; n inverted={int(np.sum(d <= 0))}")
assert bool(np.any(d <= 0.0)), "CONTROL T2 FAILED: map unexpectedly injective at the stop"
xg = qc.fc.geo_grid(float(np.min(eng.X)) * 1.0001, float(np.max(eng.X)), 481)
Q, _dep = qc.cic_enclosed(xg, eng.X, eng.dlam)
tot = float(Q[-1])
print(f"CIC enclosed charge total = {tot:.12f} (lam_max=100)")
assert abs(tot - 100.0) < 1e-12, f"CONTROL T2 FAILED: charge not conserved ({tot})"
print("CONTROL T2 PASS: inversion at the stop and exact charge conservation in the sum")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.

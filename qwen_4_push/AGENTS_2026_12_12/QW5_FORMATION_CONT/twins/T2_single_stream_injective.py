"""TWIN T2 (must FAIL on content): claims the single-stream label map stays injective
at the frozen stop (strictly increasing shell radii). The stop is the first inversion,
so the claim is false."""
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
print(f"R1 stop at tau={stop['tau']:.4f}; min dX={d.min():+.3e}; n inverted={int(np.sum(d <= 0))}")
assert bool(np.all(d > 0.0)), ("TWIN T2 CLAIM FALSE: the single-stream map is NOT injective at "
                               "the stop (an adjacent pair has inverted)")
print("TWIN T2 unexpectedly PASSED")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.

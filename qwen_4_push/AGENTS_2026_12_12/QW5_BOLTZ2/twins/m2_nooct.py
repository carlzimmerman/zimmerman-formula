#!/usr/bin/env python3
"""TWIN M2 (must FAIL on content): drop the neutrino octupole (N_l = 0 for l >= 3).

FROZEN_CRITERIA section 7 predicts the TT C_l shifts by more than 0.1 cosmic variance
somewhere in l = 2..l_max.  QW4_BOLTZ's M2 diverged numerically (the l = 2 truncation is
unstable); if it diverges again the twin is recorded NOT EVALUATED and the instability is named.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import qw5_boltz2_recomb as R
import qw5_boltz2_solve as SOL


def frozen_stat(a, b):
    a, b = np.asarray(a), np.asarray(b)
    n = min(len(a), len(b))
    l = np.arange(2, 2 + n)
    return float(np.max(np.abs(b[:n] - a[:n]) / (np.maximum(np.abs(a[:n]), 1e-300)
                                                  * np.sqrt(2.0 / (2 * l + 1)))))


if __name__ == "__main__":
    ref = SOL.run_one(nmax=120, lmax=500, tcl=2.0, dtmax=0.2, tag="M2_ref", verbose=False)
    d = SOL.run_one(nmax=120, lmax=500, tcl=2.0, dtmax=0.2, mutate="nooct", tag="M2_nooct",
                    verbose=True)
    print("TWIN M2: neutrino hierarchy truncated at l = 2")
    TT = np.array(d["TT"]) if d.get("TT") else np.array([])
    if len(TT) == 0 or not np.all(np.isfinite(TT)):
        print("  the mutated run did not return finite C_l -> NOT EVALUATED (truncation unstable)")
    else:
        s = frozen_stat(np.array(ref["TT"]), TT)
        print(f"  max shift = {s:.3f} cosmic variance (line 0.1) -> "
              f"{'BITES as predicted' if s > 0.1 else 'DOES NOT BITE'}")
    print()
    print("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    print("footings never pooled; adopts nothing; changes no gate word.")

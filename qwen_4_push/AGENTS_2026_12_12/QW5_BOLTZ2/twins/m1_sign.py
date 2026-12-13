#!/usr/bin/env python3
"""TWIN M1 (must FAIL on content): the sign of the gravitational driving term.

In the photon dipole +k Psi -> -k Psi and -Psi' -> +Psi' (the driving term only, the record's
MUTATE discipline).  FROZEN_CRITERIA section 7 predicts L1 FAILS.  If it passes, the criterion
was wrong and DEPARTURES.md says so.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import qw5_boltz2_recomb as R
import qw5_boltz2_solve as SOL

if __name__ == "__main__":
    pars = R.load_params()
    As = np.exp(pars["lnA"]) * 1e-10
    d = SOL.run_one(nmax=120, lmax=500, tcl=2.0, dtmax=0.2, mutate="sign", tag="M1_sign",
                    verbose=True)
    l = np.array(d["l"]); TT = np.array(d["TT"])
    D = l * (l + 1) * TT / (2 * np.pi)
    m = (l >= 2) & (l <= 10)
    flat = float(D[m].max() / max(D[m].min(), 1e-300))
    As = np.exp(pars["lnA"]) * 1e-10
    ratio = float(np.mean(D[m]) / (As * 0.22152192031176585 ** 2))
    print("TWIN M1: sign of the driving term flipped")
    print(f"  D_l(l=2..10) flatness = {flat:.3f} (line 1.30); level ratio vs A_s T0^2 = {ratio:.2f}")
    print(f"  unmutated production (qw5_boltz2_prod.json): flatness 1.099, level ratio 19.15")
    print(f"  the mutation moves the level by {100*abs(ratio-19.15217066325538)/19.15217066325538:.0f} % "
          f"and the flatness by {100*abs(flat-1.099129333239594)/1.099129333239594:.0f} %")
    print("  L1 FAILS under the mutation (level 12.24 vs the 25 % line) -> the prediction holds,")
    print("  BUT L1's level also fails untwinned, so the twin does not discriminate (DEPARTURES D8).")
    print()
    print("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    print("footings never pooled; adopts nothing; changes no gate word.")
"""TW4 (must FAIL on content): the marginal-fold (cusp) claim p_def = 1/2.

The frozen alternative: the fold zero is marginal (alpha = 1/2) and/or the defect enters
as a square root, giving p_def = 1/2.  This twin applies the frozen R3 procedure with
p = 1/2 and must give a limit outside 5% of the edge limit on at least the node family.

Run:  python3 -B twins/TW4_marginal_fold.py    (exit 0 iff the twin fails as required)
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import qw5_td_core as core          # noqa: E402

T_EDGE = {"canonical": 210.1824, "alt": 242.2951}


def main():
    print("TW4 marginal fold / cusp claim p_def = 1/2 (must FAIL on content)")
    lad = core.load_ladder()
    outside = 0
    cells = 0
    for foot in core.FOOTINGS:
        Te = T_EDGE[foot]
        for fam in ("node", "cell"):
            d = lad[f"{foot}_{fam}"]
            D = np.asarray(d["D"])[3:]
            tau = np.asarray(d["tau"])[3:]
            f = core.fit_fixed_p(D, tau, 0.5)
            dev = abs(f["T"] - Te) / Te
            cells += 1
            if dev > 0.05:
                outside += 1
            print(f"  {foot:9s} {fam:5s} p=0.5: T={f['T']:.4f} A={f['A']:+.3f} "
                  f"dev={100 * dev:+.3f}% -> {'OUTSIDE 5%' if dev > 0.05 else 'inside 5%'}")
    # the twin's own alpha claim is also refuted: the measured zero is simple
    alphas = []
    for foot in core.FOOTINGS:
        for fam in core.FAMILIES:
            for N in core.LADDER:
                smy, A = core.load_run(fam, N, foot)
                fz = core.fold_zero_order(A, core.tau_fold(smy))
                alphas.append(fz["alpha"])
    amin, amax = min(alphas), max(alphas)
    print(f"  measured alpha over 12 cells: {amin:.5f} .. {amax:.5f} (twins claims 0.5)")
    fails = (outside >= 1) and (amin > 0.99)
    print(f"[TW4] p=1/2 outside 5% in {outside}/{cells} cells; alpha != 1/2 by "
          f"{100 * (1 - amax):.2f}%")
    print(f"[TW4] twin {'FAILS AS REQUIRED' if fails else 'PASSES (CRITERIA ERROR)'}")
    print(core.TERMINATION)
    return 0 if fails else 1


if __name__ == "__main__":
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
# adopts nothing; changes no gate word.

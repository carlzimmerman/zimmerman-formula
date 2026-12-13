"""TW3 (must FAIL on content): attribute the defect to the TOTAL charge instead of lambda_0.

The edge family carries 100*N/(N-1) > 100 of label charge, i.e. MORE than the node family
(100); node and cell carry the SAME total charge.  A total-charge channel therefore
predicts

    R_node = R_cell      (same q_tot)        -> ratio 1,
    R_edge != 0          (largest q_tot)     -> the edge family is the most displaced.

The measured response is R_node/R_cell = 1.49 (N=120) .. 1.95 (N=3840), i.e. the
lambda_0 ratio, not 1.  The twin fails on content iff that prediction is refuted.

Run:  python3 -B twins/TW3_total_charge.py    (exit 0 iff the twin fails as required)
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import qw5_td_core as core          # noqa: E402


def main():
    print("TW3 total-charge assignment of the defect (must FAIL on content)")
    lad = core.load_ladder()
    refuted = 0
    cells = 0
    for foot in core.FOOTINGS:
        for i, N in enumerate(core.LADDER):
            Rn = lad[f"{foot}_edge"]["tau"][i] - lad[f"{foot}_node"]["tau"][i]
            Rc = lad[f"{foot}_edge"]["tau"][i] - lad[f"{foot}_cell"]["tau"][i]
            ratio = Rn / Rc
            err = abs(1.0 - ratio) / ratio          # predicted ratio = 1
            cells += 1
            if err > 0.10:
                refuted += 1
            if i in (0, 5):
                print(f"  {foot:9s} N={N:4d} predicted R_node/R_cell=1.000; measured "
                      f"{ratio:.4f} (R_node={Rn:.3f}, R_cell={Rc:.3f}) -> error "
                      f"{100 * err:.1f}%")
    q_tot_edge = 100.0 * 3840 / 3839
    print(f"  total charge: edge={q_tot_edge:.5f} vs node=cell=100.0 (the twin's whole "
          f"content); measured R_node != R_cell at every rung")
    fails = (refuted == cells)
    print(f"[TW3] the total-charge prediction is refuted in {refuted}/{cells} cells")
    print(f"[TW3] twin {'FAILS AS REQUIRED' if fails else 'PASSES (CRITERIA ERROR)'}")
    print(core.TERMINATION)
    return 0 if fails else 1


if __name__ == "__main__":
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
# adopts nothing; changes no gate word.

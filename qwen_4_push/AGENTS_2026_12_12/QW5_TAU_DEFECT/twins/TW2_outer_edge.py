"""TW2 (must FAIL on content): assign the defect to the OUTER edge instead of the inner.

The frozen derivation assigns the defect to the shell nearest the INNER boundary.  The
twin assigns it to the shell nearest the OUTER boundary: the distance of the last label
from lambda_max = 100, i.e. lam_out = max(0, 100 - lambda_last):

    node  lambda_last = 100            -> lam_out = 0
    cell  lambda_last = 100 - D/2      -> lam_out = D/2
    edge  lambda_last = 100*N/(N-1)>100 -> lam_out = 0

so the predicted delta_J ratio node:cell is 0:1, and the predicted fold-time ordering is
node LAST (it is measured FIRST).  Both predictions are compared with the stored ladder.

Run:  python3 -B twins/TW2_outer_edge.py    (exit 0 iff the twin fails as required)
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import qw5_td_core as core          # noqa: E402


def lam_out(family, N):
    last = (core.LAM_MAX if family == "node"
            else core.LAM_MAX - 0.5 * core.D_of(N) if family == "cell"
            else core.LAM_MAX * N / (N - 1))
    return max(0.0, core.LAM_MAX - last)


def main():
    print("TW2 wrong edge assignment: defect at the OUTER boundary (must FAIL on content)")
    print("  rung  predicted node:cell   measured delta_J node:cell   ratio error")
    worst = 0.0
    for foot in core.FOOTINGS:
        for N in core.LADDER:
            lo_n = lam_out("node", N)
            lo_c = lam_out("cell", N)
            pred = lo_n / lo_c if lo_c > 0 else float("inf")
            m = core.matched_dj(N, foot)
            meas = m["ratio_node_cell"]
            err = abs(pred - meas) / meas
            worst = max(worst, err)
            print(f"  {foot:9s} N={N:4d} predicted={pred:.3f} measured={meas:.5f} "
                  f"error={100 * err:.1f}%")
    # sign/ordering prediction: an outer-edge defect would leave node unshifted (lam_out=0)
    # and shift edge most (largest lam_out for edge? edge lam_out=0 too) -> node LAST among
    # the defect-carrying families; the measurement has node FIRST at every rung.
    lad = core.load_ladder()
    refuted_order = False
    for foot in core.FOOTINGS:
        tau_n = lad[f"{foot}_node"]["tau"]
        tau_e = lad[f"{foot}_edge"]["tau"]
        if all(tn < te for tn, te in zip(tau_n, tau_e)):
            refuted_order = True
    fails = (worst > 0.10) or refuted_order
    print(f"[TW2] worst ratio error {100 * worst:.1f}% (band 5%); ordering prediction "
          f"'node folds last' is {'REFUTED (node folds first at every rung)' if refuted_order else 'not refuted'}")
    print(f"[TW2] twin {'FAILS AS REQUIRED' if fails else 'PASSES (CRITERIA ERROR)'}")
    print(core.TERMINATION)
    return 0 if fails else 1


if __name__ == "__main__":
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
# adopts nothing; changes no gate word.

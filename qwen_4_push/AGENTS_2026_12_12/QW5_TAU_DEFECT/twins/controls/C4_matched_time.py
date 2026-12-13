"""C4 control (must PASS): the matched-time arithmetic of R1.

delta_J(edge) is zero identically by construction, and delta_J(cell)/delta_J(node) must be
the exact reciprocal of R1's ratio (and equal to 1/2 to the measured accuracy).  This
controls the arithmetic of R1, not its physics.

Run:  python3 -B twins/controls/C4_matched_time.py    (exit 0 iff PASS)
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
LANE = HERE.parent.parent
sys.path.insert(0, str(LANE))
import qw5_td_core as core          # noqa: E402


def main():
    print("C4 matched-time control (must PASS)")
    ok_all = True
    worst_rec = 0.0
    worst_half = 0.0
    for foot in core.FOOTINGS:
        for N in core.LADDER:
            m = core.matched_dj(N, foot)
            de = m["dj"]["edge"]
            rec = m["ratio_cell_node"] * m["ratio_node_cell"]
            worst_rec = max(worst_rec, abs(rec - 1.0))
            worst_half = max(worst_half, abs(m["ratio_cell_node"] - 0.5))
            ok = (de == 0.0) and (abs(rec - 1.0) <= 1e-12)
            ok_all = ok_all and ok
            print(f"  {foot:9s} N={N:4d} delta_J(edge)={de:+.1e} "
                  f"ratio(cell/node)={m['ratio_cell_node']:.6f} "
                  f"ratio(node/cell)={m['ratio_node_cell']:.6f} "
                  f"product={rec:.15f} -> {'PASS' if ok else 'FAIL'}")
    ok = ok_all and (worst_half <= 0.026)
    print(f"  worst |product-1| = {worst_rec:.2e}; worst |ratio_cell_node-0.5| = "
          f"{worst_half:.5f} (<= 0.026, the exact mirror of R1's [1.90,2.10] band)")
    print(f"[C4] {'PASS' if ok else 'FAIL'}")
    print(core.TERMINATION)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
# adopts nothing; changes no gate word.

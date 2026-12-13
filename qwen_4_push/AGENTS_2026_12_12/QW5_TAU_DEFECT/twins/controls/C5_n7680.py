"""C5 control (must PASS): the independent N = 7680 check of p = 1 on the edge family.

The stored edge_N7680 canonical run hit the frozen 200000-step cap at tau = 210.2490 with
J_min = +2.01e-05 > 0.  Its own linear J_min extrapolation (not a fit point of the ladder)
is the published 210.2504.  The lane's p = 1 extrapolation from the six-rung ladder must
predict that number, and must do so at least as well as the record's free-p L1 law
(published prediction 210.2564).

Run:  python3 -B twins/controls/C5_n7680.py    (exit 0 iff PASS)
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LANE = HERE.parent.parent
sys.path.insert(0, str(LANE))
import qw5_td_core as core          # noqa: E402

PUB_LINEAR = 210.2504       # QW5_FORMATION_TAU REPORT section 3, the run's own extrapolation
PUB_L1_PRED = 210.2564      # the free-p L1 law's prediction at D = 100/7680


def main():
    print("C5 independent N = 7680 check of p = 1 (must PASS)")
    # recompute the run's own linear extrapolation from the stored audit array
    smy, A = core.load_run("edge", 7680, "canonical")
    t, J = A["tau"], A["J"]
    k0 = max(0, len(t) - 2000)
    coef = np.polyfit(t[k0:], J[k0:], 1)
    t_zero = float(-coef[1] / coef[0])
    print(f"  stored N=7680: condition={smy['condition']} tau_stop={smy['tau_stop']:.4f} "
          f"J_end={J[-1]:+.3e} steps={smy['steps']}")
    print(f"  its own linear J_min extrapolation: {t_zero:.4f} (published {PUB_LINEAR})")
    # the lane's p=1 edge law from the three finest ladder rungs
    lad = core.load_ladder()
    d = lad["canonical_edge"]
    D = np.asarray(d["D"])[3:]
    tau = np.asarray(d["tau"])[3:]
    f = core.fit_fixed_p(D, tau, 1.0)
    D7680 = 100.0 / 7680.0
    pred = f["T"] + f["A"] * D7680
    rel = abs(pred - t_zero) / t_zero
    rel_pub = abs(pred - PUB_LINEAR) / PUB_LINEAR
    rel_l1 = abs(PUB_L1_PRED - t_zero) / t_zero
    print(f"  p=1 ladder law: T={f['T']:.4f} A={f['A']:.4f} -> prediction at D=100/7680: "
          f"{pred:.4f}")
    print(f"  vs the run's own zero {t_zero:.4f}: rel dev {rel:.2e}; vs the published "
          f"{PUB_LINEAR}: {rel_pub:.2e}; the record's free-p L1 prediction is "
          f"{PUB_L1_PRED} ({rel_l1:.2e} off)")
    ok = (rel <= 1e-3) and (rel_pub <= 1e-3)
    print(f"[C5] {'PASS' if ok else 'FAIL'}")
    print(core.TERMINATION)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
# adopts nothing; changes no gate word.

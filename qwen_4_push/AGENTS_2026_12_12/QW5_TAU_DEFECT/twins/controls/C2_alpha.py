"""C2 control (must PASS): reproduce the published fold-zero exponent alpha = 1.000.

QW5_FORMATION_CONT T1(d) publishes: "over the last 200 steps with dt > 1e-7 the fit is
alpha = 1.000 with R2 = 1.000 on 7/7".  This control re-applies that exact window rule to
the stored audit arrays and checks the statement on the node family at N = 240 and on all
12 (family x rung) cells.

Run:  python3 -B twins/controls/C2_alpha.py    (exit 0 iff PASS)
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LANE = HERE.parent.parent
sys.path.insert(0, str(LANE))
import qw5_td_core as core          # noqa: E402


def alpha_window(A, tau_f, last_n=200, dt_min=1e-7):
    """The published rule: last 200 steps whose dt > 1e-7, fit ln J vs ln(tau_f - tau)."""
    t, J = A["tau"], A["J"]
    dt = np.diff(t)
    good = np.flatnonzero(dt > dt_min)
    if len(good) == 0:
        return None
    k0 = int(good[-1])
    lo = max(0, k0 - last_n)
    sl = slice(lo, k0 + 1)
    d = tau_f - t[sl]
    y = J[sl]
    ok = (d > 0) & (y > 0)
    if ok.sum() < 8:
        return None
    x = np.log(d[ok])
    yy = np.log(y[ok])
    alpha, logc = np.polyfit(x, yy, 1)
    pred = alpha * x + logc
    ss = float(np.sum((yy - pred) ** 2))
    tot = float(np.sum((yy - yy.mean()) ** 2))
    r2 = 1.0 - ss / tot if tot > 0 else np.nan
    return dict(alpha=float(alpha), c=float(np.exp(logc)), r2=float(r2), n=int(ok.sum()))


def main():
    print("C2 alpha reproduction (must PASS)")
    print("   rule: last 200 steps with dt > 1e-7, ln J vs ln(tau_f - tau)")
    smy, A = core.load_run("node", 240, "canonical")
    w = alpha_window(A, core.tau_fold(smy))
    ok_n240 = (abs(w["alpha"] - 1.0) <= 1e-3) and (w["r2"] >= 0.999)
    print(f"  node N=240 (the published statement): alpha={w['alpha']:.6f} "
          f"R2={w['r2']:.7f} n={w['n']} -> {'PASS' if ok_n240 else 'FAIL'}")
    worst = 0.0
    worst_r2 = 1.0
    cells = 0
    for foot in core.FOOTINGS:
        for fam in core.FAMILIES:
            for N in core.LADDER:
                smy, A = core.load_run(fam, N, foot)
                w = alpha_window(A, core.tau_fold(smy))
                if w is None:
                    continue
                cells += 1
                worst = max(worst, abs(w["alpha"] - 1.0))
                worst_r2 = min(worst_r2, w["r2"])
    ok_all = (worst <= 1e-3) and (worst_r2 >= 0.999)
    print(f"  12 cells: worst |alpha-1| = {worst:.2e}; worst R2 = {worst_r2:.7f}; "
          f"cells={cells} -> {'PASS' if ok_all else 'FAIL'}")
    ok = ok_n240 and ok_all
    print(f"[C2] {'PASS' if ok else 'FAIL'}")
    print(core.TERMINATION)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
# adopts nothing; changes no gate word.

"""TW1 (must FAIL on content): replace the derived p_def by a fitted exponent.

The record's L1 route: tau = T + A D^p with p free over the six rungs (p scanned on the
predecessor's fixed grid, (T, A) linear per p).  If this twin reproduced the lane's
family-independence verdict the criteria would be wrong.

Run:  python3 -B twins/TW1_fitted_exponent.py    (exit 0 iff the twin fails as required)
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import qw5_td_core as core          # noqa: E402

T_EDGE = {"canonical": 210.1824, "alt": 242.2951}


def fit_L1_record(D, tau):
    """The predecessor's L1 rule verbatim (free p, grid -3..3 step 0.005, (T,A) linear)."""
    D = np.asarray(D, float)
    tau = np.asarray(tau, float)
    best = None
    for p in np.linspace(-3.0, 3.0, 1201):
        X = np.vstack([np.ones_like(D), D ** p]).T
        coef, *_ = np.linalg.lstsq(X, tau, rcond=None)
        pred = X @ coef
        ss = float(np.sum((tau - pred) ** 2))
        if best is None or ss < best[0]:
            best = (ss, p, coef[0], coef[1])
    ss, p, T, A = best
    r2 = 1.0 - ss / float(np.sum((tau - tau.mean()) ** 2))
    return dict(T=float(T), A=float(A), p=float(p), r2=float(r2), ss=float(ss))


def main():
    print("TW1 fitted exponent (must FAIL on content)")
    lad = core.load_ladder()
    cells_ok = 0
    cells = 0
    for foot in core.FOOTINGS:
        Te = T_EDGE[foot]
        for fam in ("node", "cell"):
            cells += 1
            d = lad[f"{foot}_{fam}"]
            D = np.asarray(d["D"])
            tau = np.asarray(d["tau"])
            f = fit_L1_record(D, tau)
            loo = []
            for k in range(6):
                m = [i for i in range(6) if i != k]
                loo.append(fit_L1_record(D[m], tau[m])["T"])
            spread = (max(loo) - min(loo)) / f["T"]      # the record's LOO normalization
            dev = abs(f["T"] - Te) / Te
            ok = (dev <= 0.05) and (spread <= 0.10)
            cells_ok += int(ok)
            print(f"  {foot:9s} {fam:5s} fitted p={f['p']:.4f} T={f['T']:.4f} "
                  f"A={f['A']:+.2f} R2={f['r2']:.6f} dev vs edge={100 * dev:.2f}% "
                  f"LOO spread={100 * spread:.2f}% -> {'inside' if ok else 'OUTSIDE'}")
    verdict_ok = (cells_ok == cells)
    fails = not verdict_ok
    print(f"[TW1] fitted exponent reproduces the family-independence verdict: {verdict_ok} "
          f"({cells_ok}/{cells} cells inside 5% and stable)")
    print(f"[TW1] twin {'FAILS AS REQUIRED' if fails else 'PASSES (CRITERIA ERROR)'}")
    print(core.TERMINATION)
    return 0 if fails else 1


if __name__ == "__main__":
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
# adopts nothing; changes no gate word.

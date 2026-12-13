#!/usr/bin/env python3
"""TWIN T3 (must FAIL on content): the fold-sign flip.

The frozen tracker seeks the first DOWNWARD zero of min_lambda J (the compression of the
label map). This twin flips the monitored quantity: it seeks the first downward zero of
max_lambda J over the recorded inner cells (the largest expansion). That quantity is
positive and growing through the true fold, so the flipped tracker must find NO zero at
the fold time and must FAIL the frozen G1 bracket. If it found one, the fold monitor would
be sign-blind and the criteria wrong.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import twinlib as tl  # noqa: E402


def first_down_zero(t, y):
    """First downward zero of y(t) by linear interpolation (the frozen tracker's rule)."""
    y = np.asarray(y, float)
    t = np.asarray(t, float)
    neg = np.flatnonzero(y <= 0.0)
    if not len(neg):
        return None
    k = int(neg[0])
    if k == 0:
        return float(t[0])
    y0, y1 = y[k - 1], y[k]
    return float(t[k - 1] + (y0 / (y0 - y1)) * (t[k] - t[k - 1]))


def main():
    print("TWIN T3: fold-sign flip (track max cell Jacobian instead of min)")
    out = {}
    ok = True
    for foot in ("canonical",):
        for conv in ("node", "cell", "edge"):
            key = tl.tc.run_key(conv, 960, foot, 481)
            if not tl.have(key):
                continue
            s, A = tl.load(key)
            t = A["tau"]
            Jmin = A["J"]
            Jmax_inner = np.max(A["Ji"], axis=1)
            z_correct = first_down_zero(t, Jmin)
            z_flipped = first_down_zero(t, Jmax_inner)
            out[f"{foot}_{conv}"] = dict(z_correct=z_correct, z_flipped=z_flipped,
                                         Jmax_min=float(np.min(Jmax_inner)))
            print(f"  {foot:9s} {conv:5s} N=960: tracked tau*={z_correct:.4f}; flipped tracker "
                  f"finds {z_flipped}; min over time of max inner cell J = "
                  f"{np.min(Jmax_inner):+.3e}")
            if z_flipped is not None:
                ok = False
    tl.verdict("T3", ok, "the flipped tracker finds no zero at any of the three families' "
               "folds (max cell J stays > 0 throughout); the fold monitor is sign-specific")
    print(f"RESULT T3 {'FAIL' if ok else 'PASS'}")
    return ok, out


if __name__ == "__main__":
    ok, o = main()

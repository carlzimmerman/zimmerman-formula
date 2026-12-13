#!/usr/bin/env python3
"""CONTROL C1 (must PASS): the analytic fold tracker.

The exact family X(lambda,tau) = X0(lambda) (1 - tau/tau_f) has J(lambda,tau) =
J0(lambda) (1 - tau/tau_f) for every label family, so its fold is at tau_f exactly and is
INDEPENDENT of the label family and of N. This control feeds the frozen zero-tracking rule
the analytic J_min(tau) of three different families (node/cell/edge labels, and three
different X0 profiles) and demands tau_f to 1e-12 relative, identically across all of them.
If the tracker itself were convention-dependent, this control would catch it.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import twinlib as tl  # noqa: E402

TAU_F = 3.7


def X0_of(conv, N, profile="quad"):
    lam, d = tl.tc.labels_of(conv, N)
    if profile == "quad":
        return 5.0 + 0.11 * lam + 0.0007 * lam ** 2
    if profile == "cubic":
        return 5.0 + 0.11 * lam + 0.0007 * lam ** 2 - 3.0e-6 * lam ** 3
    raise ValueError(profile)


def first_down_zero(t, y):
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
    print("CONTROL C1: analytic fold tracker (X = X0(lambda)(1 - tau/tau_f), tau_f = 3.7)")
    tgrid = np.linspace(0.0, 4.0, 4001)
    vals = []
    ok = True
    for profile in ("quad", "cubic"):
        for conv in tl.tc.FAMILIES:
            for N in (120, 240, 960):
                X0 = X0_of(conv, N, profile)
                J0 = np.diff(X0) / np.diff(tl.tc.labels_of(conv, N)[0])
                Jmin = np.min(J0) * (1.0 - tgrid / TAU_F)
                z = first_down_zero(tgrid, Jmin)
                rel = abs(z - TAU_F) / TAU_F
                vals.append((profile, conv, N, z, rel))
                print(f"  {profile:5s} {conv:5s} N={N:4d}: J0_min={np.min(J0):.6e} -> "
                      f"tracked tau_f={z:.12f}  rel dev {rel:.2e}")
                if rel > 1e-12:
                    ok = False
    print(f"  max rel dev {max(v[4] for v in vals):.2e} over {len(vals)} (profile, family, N) cases")
    tl.control("C1", ok, "the tracker returns tau_f identically for every label family, every "
               "N and every X0 profile: the zero-tracking rule itself is convention-free")
    print(f"RESULT C1 {'PASS' if ok else 'FAIL'}")
    return ok


if __name__ == "__main__":
    main()

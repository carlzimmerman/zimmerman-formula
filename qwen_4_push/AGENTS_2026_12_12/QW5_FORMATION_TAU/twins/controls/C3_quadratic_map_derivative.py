#!/usr/bin/env python3
"""CONTROL C3 (must PASS): the quadratic-map derivative.

Builds a synthetic A-capture whose inner shells lie exactly on X(lambda,tau) =
a + b lambda + c lambda^2 + s tau, and demands that the D5 inner-edge derivative
(tc.inner_edge_derivative: least-squares cubic through the first six shells, evaluated at
lambda = 0) return b to 1e-10 relative for all three label families at N = 480.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import twinlib as tl  # noqa: E402

A0, B0, C0, S0 = 7.0, 0.042, 3.0e-4, 0.01


def main():
    print("CONTROL C3: quadratic-map derivative dX/dlambda at lambda = 0 (exact = 0.042)")
    ok = True
    for conv in tl.tc.FAMILIES:
        N = 480
        lam, _ = tl.tc.labels_of(conv, N)
        t = np.array([0.0, 1.0, 2.0, 3.0, 4.0])
        Xi = np.array([[A0 + B0 * lam[j] + C0 * lam[j] ** 2 + S0 * tt for j in range(8)]
                       for tt in t])
        A = dict(tau=t, Xi=Xi)
        for tq in (0.5, 1.5, 3.5):
            v = tl.tc.inner_edge_derivative(A, tq, lam, k_fit=6)
            rel = abs(v - B0) / B0
            print(f"  {conv:5s} N={N}: tau={tq}: dX/dlambda(0)={v:.15f}  exact {B0}  "
                  f"rel {rel:.2e}")
            if rel > 1e-10:
                ok = False
    tl.control("C3", ok, "the D5 derivative extractor returns the exact quadratic coefficient "
               "on every label family (the interpolant is exact for a quadratic)")
    print(f"RESULT C3 {'PASS' if ok else 'FAIL'}")
    return ok


if __name__ == "__main__":
    main()

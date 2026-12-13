#!/usr/bin/env python3
"""TWIN T4 (must FAIL on content): the two-point masquerade.

Treats the cell family's N=240 and N=960 values as the "converged limit" (their mean) and
applies the frozen convention-agreement rule to the node family's L1 limit against it. The
rule (max/min <= 1.05) must reject the pair; if it accepts, an under-refined two-point
"limit" would masquerade as the continuum value.
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import twinlib as tl  # noqa: E402


def main():
    print("TWIN T4: two-point masquerade (cell N=240/960 mean as the converged limit)")
    out = {}
    ok = True
    for foot in tl.tc.FOOTINGS:
        Ns, D, tau = tl.seq(foot, "cell", ladder=(240, 960))
        if len(tau) < 2:
            continue
        two_point = float(0.5 * (tau[0] + tau[-1]))
        Nn, Dn, tn = tl.seq(foot, "node")
        node_T = tl.fit_L1(Dn, tn)["T"]
        ratio = max(node_T, two_point) / min(node_T, two_point)
        out[foot] = dict(cell_240=float(tau[0]), cell_960=float(tau[-1]),
                         two_point_mean=two_point, node_L1_T=float(node_T), ratio=float(ratio))
        print(f"  {foot:9s}: cell 240 {tau[0]:.4f} / 960 {tau[-1]:.4f} -> two-point mean "
              f"{two_point:.4f}; node L1 T {node_T:.4f}; max/min {ratio:.4f}")
        if ratio <= 1.05:
            ok = False
    tl.verdict("T4", ok, "the frozen 5% agreement rule rejects the two-point 'limit' against "
               "the node L1 limit on every footing")
    print(f"RESULT T4 {'FAIL' if ok else 'PASS'}")
    return ok, out


if __name__ == "__main__":
    ok, o = main()

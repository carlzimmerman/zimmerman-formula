#!/usr/bin/env python3
"""CONTROL C4 (must PASS): the code-unit identity.

The lane's LadderEngine with the node family must be bit-identical to the frozen
fc.Engine / qc.AuditEngine over 200 production steps: the label array re-implementation
must not alter the acceleration path, the dt rules or the state at all.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import twinlib as tl  # noqa: E402

tc = tl.tc


def main():
    print("CONTROL C4: node-family LadderEngine vs the frozen qc.AuditEngine, 200 steps")
    bench = tc.qc.load_benchmark()
    foot = "canonical"
    R0 = bench[foot]["x_ta"]
    a = tc.LadderEngine(conv="node", lam_max=100.0, R0_x=R0, family="E1",
                        eta0=bench[foot]["eta"], footing=foot, n_lambda=240, n_x=481,
                        wall_cap=600.0)
    b = tc.qc.AuditEngine(lam_max=100.0, R0_x=R0, family="E1", eta0=bench[foot]["eta"],
                          footing=foot, n_lambda=240, n_x=481, wall_cap=600.0)
    ok = True
    for i in range(200):
        a.step_once()
        b.step_once()
        if a.stop is not None or b.stop is not None:
            break
    dx = float(np.max(np.abs(a.X - b.X)))
    dv = float(np.max(np.abs(a.V - b.V)))
    dt = abs(a.tau - b.tau)
    ok = (dx == 0.0 and dv == 0.0 and dt == 0.0)
    print(f"  after 200 steps: max|dX|={dx:.3e}  max|dV|={dv:.3e}  |dtau|={dt:.3e}")
    print(f"  bit-identical: {ok}")
    tl.control("C4", ok, "the lane's engine is the frozen engine: the re-implemented label "
               "array leaves the state bit-identical over 200 steps")
    print(f"RESULT C4 {'PASS' if ok else 'FAIL'}")
    return ok


if __name__ == "__main__":
    main()

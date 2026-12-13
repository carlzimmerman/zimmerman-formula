#!/usr/bin/env python3
"""CONTROL C2 (must PASS): the seven frozen stops at N_lambda = 240.

The frozen QW4_FORMATION run table R1..R7 (E1 canonical, E1 alt, E2, muvar, R0 = 0.5 Mpc,
R0 = 2.0 Mpc, lam_max = 50) re-run through the lane's node-family engine must reproduce
the seven published stopping times (7/7, rel <= 1e-3). This is the QW5_FORMATION_CONT C1
target: the lane's re-implemented label array is the frozen instrument for the record's own
configuration.
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import twinlib as tl  # noqa: E402

tc = tl.tc

PUBLISHED = {
    "R1": dict(tau=134.4199, family="E1", foot="canonical", lam_max=100.0),
    "R2": dict(tau=154.9558, family="E1", foot="alt", lam_max=100.0),
    "R3": dict(tau=75.3630, family="E2", foot="canonical", lam_max=100.0),
    "R4": dict(tau=133.1150, family="E1", foot="canonical", lam_max=100.0, muvar=True),
    "R5": dict(tau=53.2836, family="E1", foot="canonical", lam_max=100.0, R0_Mpc=0.5),
    "R6": dict(tau=323.5038, family="E1", foot="canonical", lam_max=100.0, R0_Mpc=2.0),
    "R7": dict(tau=194.7262, family="E1", foot="canonical", lam_max=50.0),
}

MPC = 3.0857e22


def main():
    print("CONTROL C2: the seven frozen QW4_FORMATION stops at N_lambda = 240")
    bench = tc.qc.load_benchmark()
    devs = {}
    ok = True
    for name, cfg in PUBLISHED.items():
        foot = cfg["foot"]
        r0 = (cfg["R0_Mpc"] * MPC / bench[foot]["rM_m"]) if "R0_Mpc" in cfg else None
        smy = tc.run_one("node", 240, foot, bench, wall_cap=600.0,
                         family=cfg["family"], lam_max=cfg["lam_max"], r0_x=r0,
                         muvar=cfg.get("muvar", False))[0]
        dev = abs(smy["tau_stop"] - cfg["tau"]) / cfg["tau"]
        devs[name] = float(dev)
        print(f"  {name}: observed {smy['tau_stop']:.6f}  published {cfg['tau']:.4f}  "
              f"rel {dev:.2e}  condition {smy['condition']}")
        if dev > 1e-3 or smy["condition"] != "SHELL_CROSSING":
            ok = False
    print(f"  max rel dev {max(devs.values()):.2e}, 7/7 SHELL_CROSSING: {ok}")
    tl.control("C2", ok, "the lane's engine reproduces the record's own seven stopping times "
               "to <= 1e-3 relative on every configuration")
    print(f"RESULT C2 {'PASS' if ok else 'FAIL'}")
    return ok


if __name__ == "__main__":
    main()

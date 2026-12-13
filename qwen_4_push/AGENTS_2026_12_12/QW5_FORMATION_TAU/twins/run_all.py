#!/usr/bin/env python3
"""Run every QW5_FORMATION_TAU twin (must FAIL) and control (must PASS).

Each script is executed as a subprocess in its own folder; its RESULT line is parsed.
Prints the aggregate tally. The full capture is qw5_tau_twins.out.
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
LANE = HERE.parent
TALLY = HERE / "qw5_tau_twins.json"      # read by ../qw5_tau_analyze.py (G5)
TWINS = ["T1_edge_boundary_masquerade.py", "T2_finite_limit_masquerade.py",
         "T3_fold_sign_flip.py", "T4_two_point_masquerade.py"]
CONTROLS = ["C1_analytic_fold_tracker.py", "C2_frozen_stops.py",
            "C3_quadratic_map_derivative.py", "C4_engine_identity.py"]


def main():
    ok_all = True
    tally = []
    items = []
    for name in TWINS:
        p = subprocess.run([sys.executable, "-B", str(HERE / name)],
                           cwd=str(LANE), capture_output=True, text=True)
        out = p.stdout + p.stderr
        print(out)
        res = [ln for ln in out.splitlines() if ln.startswith("RESULT ")]
        good = bool(res) and res[-1].strip().endswith("FAIL")     # twins must FAIL on content
        tally.append(("twin", name, good, p.returncode))
        items.append(dict(kind="twin", file=name, result=(res[-1].split()[-1] if res else None),
                          ok_as_required=good, rc=p.returncode,
                          tail=out.strip().splitlines()[-14:]))
        if not good:
            ok_all = False
    for name in CONTROLS:
        p = subprocess.run([sys.executable, "-B", str(HERE / "controls" / name)],
                           cwd=str(LANE), capture_output=True, text=True)
        out = p.stdout + p.stderr
        print(out)
        res = [ln for ln in out.splitlines() if ln.startswith("RESULT ")]
        good = bool(res) and res[-1].strip().endswith("PASS")
        tally.append(("control", name, good, p.returncode))
        items.append(dict(kind="control", file=name, result=(res[-1].split()[-1] if res else None),
                          ok_as_required=good, rc=p.returncode,
                          tail=out.strip().splitlines()[-14:]))
        if not good:
            ok_all = False
    print("\n### tally")
    for kind, name, good, rc in tally:
        print(f"  {kind:7s} {name:40s} {'ok' if good else 'NOT AS REQUIRED'} (exit {rc})")
    nt = sum(1 for k, _, g, _ in tally if k == "twin" and g)
    nc = sum(1 for k, _, g, _ in tally if k == "control" and g)
    print(f"\ntwins failing as required: {nt}/{len(TWINS)}; controls passing: {nc}/{len(CONTROLS)}")
    print("QW5_FORMATION_TAU TWINS OK" if ok_all else "QW5_FORMATION_TAU TWINS NOT OK")
    TALLY.write_text(json.dumps(dict(items=items, twins_failed_as_required=nt,
                                     n_twins=len(TWINS), controls_passed=nc,
                                     n_controls=len(CONTROLS), ok_all=bool(ok_all)),
                                indent=1))
    print(f"wrote {TALLY.name}")
    print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never\n"
          "pooled; adopts nothing; changes no gate word.")


if __name__ == "__main__":
    main()

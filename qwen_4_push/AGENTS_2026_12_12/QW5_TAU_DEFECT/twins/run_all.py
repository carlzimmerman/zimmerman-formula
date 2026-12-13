"""Run every TWIN and every CONTROL; a twin passes-as-required iff it exits 0.

Twins must FAIL on content (exit 0 with the content failure printed); controls must PASS
(exit 0).  A twin exiting 1 is a criteria error and is reported as such.

Run:  python3 -B twins/run_all.py
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
LANE = HERE.parent

TWINS = ["TW1_fitted_exponent.py", "TW2_outer_edge.py", "TW3_total_charge.py",
         "TW4_marginal_fold.py"]
CONTROLS = ["C1_ladder_reproduction.py", "C2_alpha.py", "C3_chord.py",
            "C4_matched_time.py", "C5_n7680.py"]


def run(script: Path):
    p = subprocess.run([sys.executable, "-B", str(script)], capture_output=True, text=True)
    return p.returncode, p.stdout


def main():
    print("QW5_TAU_DEFECT twins + controls")
    print("kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing")
    nt_ok = 0
    for name in TWINS:
        rc, out = run(HERE / name)
        print(f"\n----- TWIN {name} (exit {rc})")
        print(out.rstrip())
        nt_ok += int(rc == 0)
    nc_ok = 0
    for name in CONTROLS:
        rc, out = run(HERE / "controls" / name)
        print(f"\n----- CONTROL {name} (exit {rc})")
        print(out.rstrip())
        nc_ok += int(rc == 0)
    print(f"\nTWINS: {nt_ok}/{len(TWINS)} fail on content as required")
    print(f"CONTROLS: {nc_ok}/{len(CONTROLS)} pass")
    ok = (nt_ok == len(TWINS)) and (nc_ok == len(CONTROLS))
    print(f"[G5] {'PASS' if ok else 'FAIL'}")
    print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
    print("pooled; adopts nothing; changes no gate word.")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
# adopts nothing; changes no gate word.

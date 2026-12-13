#!/usr/bin/env python3
"""QW5_ACTION_TERM -- run every control; each must compile and pass (exit 0).

Run from the repository root:
    python3 -B qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/twins/controls/run_controls.py

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import os
import subprocess
import sys

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")
HERE = os.path.dirname(os.path.abspath(__file__))
NAMES = ["C1_targets.py", "C2_phantom.py", "C3_surface_law.py", "C4_ledger.py",
         "C5_donor.py", "C6_compile.py"]


def main():
    bad = []
    for n in NAMES:
        p = os.path.join(HERE, n)
        r = subprocess.run([sys.executable, "-B", p], capture_output=True, text=True)
        last = [ln for ln in r.stdout.splitlines() if ln.strip()][-2:] if r.stdout else []
        print("%-18s exit %d   %s" % (n, r.returncode, " | ".join(last)))
        if r.returncode != 0:
            bad.append(n)
            if r.stderr:
                print("   stderr tail:", r.stderr.strip().splitlines()[-1])
    print()
    print("controls passing: %d/%d" % (len(NAMES) - len(bad), len(NAMES)))
    if bad:
        print("FAILED:", bad)
        return 1
    print("ALL CONTROLS COMPILE AND PASS")
    print(TERM)
    return 0


if __name__ == "__main__":
    sys.exit(main())
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

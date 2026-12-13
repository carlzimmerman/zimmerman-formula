#!/usr/bin/env python3
"""QW5_ACTION_TERM -- run the frozen checker over every twin; all six must FAIL on content.

For each twin: check.py must exit nonzero AND the twin's named test must be among the failures.
Exit 0 iff all six are caught by their own test.

Run from the repository root:
    python3 -B qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/twins/run_twins.py

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import json
import os
import subprocess
import sys

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")
LANE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TW = os.path.dirname(os.path.abspath(__file__))
CHECK = os.path.join(LANE, "scripts", "check.py")

NAMES = ["TW1_drop_channel", "TW2_double_flux", "TW3_unmatch_ledger", "TW4_fold_delivers",
         "TW5_action_supplies", "TW6_steady_source"]


def main():
    bad = []
    for name in NAMES:
        p = os.path.join(TW, name + ".json")
        with open(p) as fh:
            m = json.load(fh)["twin"]
        r = subprocess.run([sys.executable, "-B", CHECK, "--candidate", p],
                           capture_output=True, text=True)
        fails = [ln.split()[0] for ln in r.stdout.splitlines() if ln.split()[1:2] == ["FAIL"]]
        caught = r.returncode != 0 and m["must_fail"] in fails
        print("%-22s must fail %-14s -> %s   (fails: %s)" %
              (name, m["must_fail"], "FAILED AS REQUIRED" if caught else "NOT CAUGHT",
               ",".join(fails) if fails else "-"))
        if not caught:
            bad.append(name)
    print()
    print("twins caught by their named test: %d/%d" % (len(NAMES) - len(bad), len(NAMES)))
    if bad:
        print("NOT CAUGHT:", bad)
        return 1
    print("ALL SIX TWINS FAIL ON CONTENT")
    print(TERM)
    return 0


if __name__ == "__main__":
    sys.exit(main())
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

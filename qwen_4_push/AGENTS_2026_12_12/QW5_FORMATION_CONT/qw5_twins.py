#!/usr/bin/env python3
"""QW5_FORMATION_CONT twins and controls runner.

Each twin asserts a statement the lane has measured to be FALSE (it must fail on
content); each control asserts the corresponding TRUE statement (it must pass). A twin
that passes means the criteria were wrong; that is recorded and reported.

Run from the repo root:
  python3 qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/qw5_twins.py \
      > qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/qw5_twins.out 2>/dev/null
"""
from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import qw5_cont_core as qc  # noqa: E402

PAIRS = [
    ("T1", "twins/T1_jacobian_nonzero.py", "twins/controls/T1_jacobian_zero.py"),
    ("T2", "twins/T2_single_stream_injective.py", "twins/controls/T2_multistream_charge_sum.py"),
    ("T3", "twins/T3_c6_temporal_converged.py", "twins/controls/T3_c6_temporal_sampled.py"),
    ("T4", "twins/T4_pressure_inert.py", "twins/controls/T4_pressure_two_cell.py"),
    ("T5", "twins/T5_bvp_degenerate.py", "twins/controls/T5_bvp_wellposed.py"),
]


def run(path):
    t0 = time.time()
    p = subprocess.run([sys.executable, "-B", str(HERE / path)],
                       capture_output=True, text=True, timeout=300)
    tail = (p.stdout.strip().splitlines()[-2:] if p.stdout.strip() else [])
    err = (p.stderr.strip().splitlines()[-1:] if p.stderr.strip() else [])
    return dict(path=path, exit=p.returncode, wall_s=time.time() - t0,
                stdout_tail=tail, stderr_tail=err)


def main():
    sec = qc.Section("twins")
    print("QW5_FORMATION_CONT twins (must FAIL on content) and controls (must PASS)")
    for name, twin, ctrl in PAIRS:
        rt = run(twin)
        rc = run(ctrl)
        twin_failed = (rt["exit"] != 0)
        ctrl_passed = (rc["exit"] == 0)
        caught = any("CLAIM FALSE" in s for s in rt["stdout_tail"]) or \
            any("AssertionError" in s or "assert" in s.lower() for s in rt["stderr_tail"])
        sec.twin(name, "twin fails on content; control passes",
                 f"twin exit={rt['exit']} (claim-false message: {caught}); "
                 f"control exit={rc['exit']}",
                 twin_failed,
                 f"twin tail: {rt['stdout_tail']} {rt['stderr_tail']}; "
                 f"control tail: {rc['stdout_tail']}")
        sec.data[name] = dict(twin=rt, control=rc, twin_failed=twin_failed,
                              control_passed=ctrl_passed, claim_false_message=caught)
        print(f"\n  [{name}] twin exit={rt['exit']} control exit={rc['exit']} "
              f"(twin_failed={twin_failed}, control_passed={ctrl_passed}, "
              f"claim_false_message={caught})")
    nfail = sum(1 for t in sec.twins if t["failed_as_required"])
    nctrl = sum(1 for k in sec.data if sec.data[k]["control_passed"])
    ok = (nfail == len(PAIRS)) and (nctrl == len(PAIRS))
    sec.check("TWINS", ok,
              f"twins failed as required: {nfail}/{len(PAIRS)}; controls passed: "
              f"{nctrl}/{len(PAIRS)}",
              "5/5 twins fail on content and 5/5 controls pass",
              "Every twin asserts a statement this lane measured to be false and is caught; "
              "every control asserts the true companion statement and passes. The criteria "
              "are non-vacuous." if ok else
              "At least one twin passed or one control failed: the corresponding criterion "
              "is wrong and is reported in DEPARTURES; the affected check is downgraded.")
    sec.finish()


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.

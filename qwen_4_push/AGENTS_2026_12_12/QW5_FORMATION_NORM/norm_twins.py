#!/usr/bin/env python3
"""QW5_FORMATION_NORM numeric twins (must FAIL on content) and controls (must PASS).

Each twin asserts a statement this lane has measured to be false and exits
non-zero with a CLAIM FALSE message; each control asserts the true companion and
exits 0. A twin that passes means the corresponding criterion is wrong; that is
recorded in DEPARTURES and the affected check is downgraded, never waived.

Run from the repo root:
  python3 -B qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM/norm_twins.py \
      > qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM/norm_twins.out 2>/dev/null

Also appends the result to QW5_FORMATION_NORM_results.json under "twins_numeric".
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
import norm_core as nc  # noqa: E402

PAIRS = [
    ("T1", "twins/T1_drop_jacobian.py", "twins/controls/T1_with_jacobian.py"),
    ("T2", "twins/T2_double_phantom.py", "twins/controls/T2_single_phantom.py"),
    ("T3", "twins/T3_eulerian_diagnostic.py", "twins/controls/T3_boundary_flux.py"),
    ("T4", "twins/T4_fitted_masquerade.py", "twins/controls/T4_target_independent.py"),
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
    print("QW5_FORMATION_NORM numeric twins (must FAIL on content) and controls (must PASS)")
    rows = {}
    for name, twin, ctrl in PAIRS:
        rt = run(twin)
        rc = run(ctrl)
        twin_failed = (rt["exit"] != 0)
        ctrl_passed = (rc["exit"] == 0)
        caught = any("CLAIM FALSE" in s for s in rt["stdout_tail"]) or \
            any("CLAIM FALSE" in s for s in rt["stderr_tail"])
        rows[name] = dict(twin=rt, control=rc, twin_failed=twin_failed,
                          control_passed=ctrl_passed, claim_false_message=caught)
        print(f"  [{name}] twin exit={rt['exit']} control exit={rc['exit']} "
              f"(twin_failed={twin_failed}, control_passed={ctrl_passed}, "
              f"claim_false_message={caught})")
        print(f"        twin tail: {rt['stdout_tail']} {rt['stderr_tail']}")
        print(f"        control tail: {rc['stdout_tail']} {rc['stderr_tail']}")
    nfail = sum(1 for r in rows.values() if r["twin_failed"])
    nctrl = sum(1 for r in rows.values() if r["control_passed"])
    ok = (nfail == len(PAIRS)) and (nctrl == len(PAIRS))
    print(f"\n[C9] numeric twins failed as required: {nfail}/{len(PAIRS)}; "
          f"controls passed: {nctrl}/{len(PAIRS)} -> {'PASS' if ok else 'FAIL'}")
    if not ok:
        print("A twin passed or a control failed: the criteria are wrong (DEPARTURES).")

    res_path = HERE / "QW5_FORMATION_NORM_results.json"
    if res_path.exists():
        res = json.loads(res_path.read_text())
        res["twins_numeric"] = dict(ok=bool(ok), n_fail=nfail, n_pass=nctrl,
                                    n=len(PAIRS), rows=rows,
                                    threshold="4/4 twins fail on content; 4/4 controls pass")
        res_path.write_text(json.dumps(res, indent=1))
        print(f"updated {res_path.name}")
    print(nc.TERMINATION)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.

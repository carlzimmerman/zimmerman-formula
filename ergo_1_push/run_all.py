#!/usr/bin/env python3
"""Reproduce ERGO1: symbolic/numeric checks, mutation, and the Lean build."""

import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
RUN = HERE / "run"


def run(label, args, expect_zero=True):
    r = subprocess.run(args, cwd=REPO, capture_output=True, text=True)
    log = RUN / f"{label}.out"
    log.write_text(r.stdout + r.stderr)
    (RUN / f"{label}.exit").write_text(f"{r.returncode}\n")
    print(f"{label}: exit={r.returncode} (expected {'zero' if expect_zero else 'non-zero'})")
    if expect_zero and r.returncode != 0:
        print((r.stdout + r.stderr)[-12000:])
        raise SystemExit(1)
    if not expect_zero and r.returncode == 0:
        print((r.stdout + r.stderr)[-12000:])
        raise SystemExit(1)
    return r


def main():
    RUN.mkdir(exist_ok=True)
    main_run = run("verify_main", [sys.executable, "-B", "ergo_1_push/verify.py"])
    run("verify_mutate", [sys.executable, "-B", "ergo_1_push/verify.py", "--mutate"],
        expect_zero=False)
    lean = run("lean_build_driver", [sys.executable, "-B", "ergo_1_push/lean/build.py"])
    run("premise_audit", [sys.executable, "-B", "ergo_1_push/audit_premises.py"])
    main_report = json.loads((RUN / "verification.json").read_text())
    mutated_report = json.loads((RUN / "mutate_verification.json").read_text())
    failed_mutants = [c["id"] for c in mutated_report["checks"] if not c["pass"]]
    assert main_report["passed"] == main_report["total"] == 16, main_report
    assert mutated_report["passed"] == 15 and mutated_report["total"] == 16, mutated_report
    assert failed_mutants == ["N3"], failed_mutants
    summary = {
        "main_verification": main_report,
        "mutated_verification": {
            "passed": mutated_report["passed"],
            "total": mutated_report["total"],
            "failed_checks": failed_mutants,
            "expected_failed_checks": ["N3"],
        },
        "lean": json.loads((RUN / "lean_build.json").read_text()),
        "premise_audit": json.loads((RUN / "premise_audit.json").read_text()),
        "result": "PASS",
    }
    (RUN / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("ERGO1 RUN ALL: PASS")


if __name__ == "__main__":
    main()
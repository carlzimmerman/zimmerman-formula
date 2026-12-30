#!/usr/bin/env python3
"""Reproduce every wave-2 theory/synthetic check (never the graded SPARC fit).

Runs the two Lean builds, the independent numeric checks, and both W2-C
non-graded selftests.  Writes wave2/theory_verification.json and exits nonzero
if any component fails.  The graded real-data fit is deliberately not invoked.
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def run(label, cwd, script, *args):
    p = subprocess.run([sys.executable, "-B", script, *args], cwd=cwd,
                       text=True, capture_output=True)
    log = HERE / f"repro_{label}.out"
    log.write_text(p.stdout + p.stderr)
    return dict(label=label, returncode=p.returncode,
                log=str(log.relative_to(HERE)), ok=p.returncode == 0)


def main():
    checks = []
    checks.append(run("w2a_lean", HERE / "static_reduction", "build.py"))
    checks.append(run("w2a_numbers", HERE / "static_reduction",
                      "static_reduction_numbers.py"))
    checks.append(run("w2b_lean", HERE / "covariant_gate", "build.py"))
    checks.append(run("w2b_numbers", HERE / "covariant_gate", "w2b_checks.py"))
    checks.append(run("w2c_selftest", HERE / "empirical_fullrecord",
                      "fullrecord.py", "--selftest"))
    checks.append(run("w2c_independent_selftest", HERE / "empirical_fullrecord",
                      "verify_fullrecord.py", "--selftest"))
    summary = {"checks": checks, "all_ok": all(c["ok"] for c in checks)}
    # Include the machine-readable headline artefacts that the lane scripts write.
    for rel in ("static_reduction/lean_build.json",
                "static_reduction/static_reduction_numbers.json",
                "covariant_gate/w2b_checks.out",
                "empirical_fullrecord/selftest.json",
                "empirical_fullrecord/selftest_independent.json"):
        p = HERE / rel
        summary[rel] = {"exists": p.exists(), "bytes": p.stat().st_size if p.exists() else 0}
    (HERE / "theory_verification.json").write_text(json.dumps(summary, indent=2))
    for c in checks:
        print(f"{c['label']:28s} rc={c['returncode']} ok={c['ok']} log={c['log']}")
    print("ALL_OK", summary["all_ok"])
    return 0 if summary["all_ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
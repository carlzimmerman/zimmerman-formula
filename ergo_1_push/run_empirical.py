#!/usr/bin/env python3
"""Reproduce the ERGO1 wave-1 empirical lanes and independent BTFR check.

The primary SPARC fit takes several minutes. No network is used and no input data are
modified. Outputs stay in the three lane directories; this script writes only the
logs and the consolidated run/empirical_summary.json.
"""

import json
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
RUN = HERE / "run"


def run(name, script, log_name):
    start = time.time()
    r = subprocess.run([sys.executable, "-B", str(script)], cwd=REPO,
                       capture_output=True, text=True, timeout=1200)
    (RUN / log_name).write_text(r.stdout + r.stderr)
    (RUN / f"{log_name}.exit").write_text(f"{r.returncode}\n")
    print(f"{name}: exit={r.returncode} seconds={time.time()-start:.1f}")
    if r.returncode != 0:
        print((r.stdout + r.stderr)[-4000:])
        raise SystemExit(r.returncode)
    return time.time() - start


def main():
    RUN.mkdir(exist_ok=True)
    timings = {}
    timings["btfr"] = run("E1 frozen SPARC comparison",
                          HERE / "empirical_btfr" / "ergo1_btfr.py",
                          "empirical_btfr.out")
    timings["btfr_independent"] = run("E1 independent optimizer reproduction",
                                      HERE / "empirical_btfr_check" / "check_btfr.py",
                                      "empirical_btfr_check.out")
    timings["edge"] = run("E2 edge arithmetic and admissibility",
                          HERE / "empirical_edge" / "e2_edge.py",
                          "empirical_edge.out")
    btfr = json.loads((HERE / "empirical_btfr" / "results.json").read_text())
    check = json.loads((HERE / "empirical_btfr_check" / "results.json").read_text())
    edge = json.loads((HERE / "empirical_edge" / "results.json").read_text())
    assert btfr["sample"]["primary_n_galaxies"] == 93
    assert btfr["sample"]["primary_n_rows"] == 2062
    assert all(btfr["footings"][f]["primary"]["verdict"]["gate"] == "PASS"
               for f in ("canonical", "alternative"))
    assert all(check["footings"][f]["de_delta"] > 9
               for f in ("canonical", "alternative"))
    assert edge["evidence_test"]["verdict"] == "NOT TESTABLE"
    assert edge["arithmetic"]["shell_ratio"]["claim_matches_exact_to_1e-15"]
    assert edge["arithmetic"]["thin_shell_projection"]["correct_integral_PASS"]
    summary = {
        "btfr": {
            "sample": [93, 2062],
            "primary": {f: btfr["footings"][f]["primary"]
                        for f in ("canonical", "alternative")},
            "robustness_deltas": {f: btfr["footings"][f]["deltas"]
                                  for f in ("canonical", "alternative")},
            "independent_optimizer_deltas": {
                f: check["footings"][f]["de_delta"]
                for f in ("canonical", "alternative")},
        },
        "edge": {
            "arithmetic_verdict": "PASS",
            "evidence_verdict": edge["evidence_test"]["verdict"],
        },
        "timings_seconds": timings,
        "result": "PASS",
    }
    (RUN / "empirical_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("ERGO1 EMPIRICAL REPRODUCTION: PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
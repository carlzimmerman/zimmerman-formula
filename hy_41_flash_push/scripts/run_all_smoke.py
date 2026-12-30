#!/usr/bin/env python3
"""Run every prepared door script in --smoke mode and aggregate the results.

Ready-to-run door harness; smoke mode only checks the mathematical setup and
known-answer controls, NOT a physical verdict. Full runs are left for later.
"""
import glob
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
RUNS = os.path.join(HERE, "..", "runs")
os.makedirs(RUNS, exist_ok=True)

SCRIPTS = sorted(glob.glob(os.path.join(HERE, "door*.py")))
summary = dict(started=time.strftime("%Y-%m-%d %H:%M:%S %Z"), results=[])
for path in SCRIPTS:
    name = os.path.basename(path)
    t0 = time.time()
    p = subprocess.run([sys.executable, "-W", "ignore", "-B", path, "--smoke"],
                       cwd=ROOT, capture_output=True, text=True)
    rec = dict(script=name, exit_code=p.returncode, seconds=round(time.time() - t0, 2),
               stdout_tail=p.stdout.strip().splitlines()[-4:] if p.stdout.strip() else [],
               stderr_tail=p.stderr.strip().splitlines()[-3:] if p.stderr.strip() else [])
    summary["results"].append(rec)
    print(f"{name:34s} exit={p.returncode}  {rec['seconds']:6.2f}s")
    if p.returncode != 0:
        print("   ", rec["stderr_tail"])
out = os.path.join(RUNS, "smoke_summary.json")
with open(out, "w") as f:
    json.dump(summary, f, indent=2)
print("wrote", out)
print("passed:", sum(1 for r in summary["results"] if r["exit_code"] == 0), "/", len(summary["results"]))
sys.exit(0 if all(r["exit_code"] == 0 for r in summary["results"]) else 1)

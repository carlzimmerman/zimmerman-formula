#!/usr/bin/env python3
"""QW7D_G0B_PHASE / qw7d_driver.py

The five frozen runs of FROZEN_CRITERIA.md section 9, nothing else:

  R1  B  canonical 10.45  N=2400 dt=0.02   the null control (G1, bit-identical to stored)
  R2  B  canonical 10.75  N=2400 dt=0.02   the R_3 series at the benchmark mass
  R3  B  alt       10.75  N=2400 dt=0.02   the R_3 series at the benchmark mass
  R4  MS canonical 10.75  N=2400 dt=0.002  the fold statistic (dense), G2/C2/C3
  R5  MS alt       10.75  N=2400 dt=0.002  the fold statistic (dense), G2/C3

Each job is one `qw7d_engine.py` subprocess under `nice -n 19`, three workers, stdout per
job to `_scratch/log_<tag>.out`. A job whose run JSON already exists is skipped, so the
driver is idempotent.

    python3 -B qw7d_driver.py            # all five
    python3 -B qw7d_driver.py R4 R5      # a subset by id

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.abspath(os.path.join(HERE, ".."))
SCRATCH = os.path.join(LANE, "_scratch")
ENGINE = os.path.join(HERE, "qw7d_engine.py")
TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never "
               "pooled; adopts nothing; changes no gate word.")

RUNS = [
    ("R1", "B", "canonical", 10.45, 2400, 0.02),
    ("R2", "B", "canonical", 10.75, 2400, 0.02),
    ("R3", "B", "alt", 10.75, 2400, 0.02),
    ("R4", "MS", "canonical", 10.75, 2400, 0.002),
    ("R5", "MS", "alt", 10.75, 2400, 0.002),
]


def tag(arm, ft, lM, N, dt):
    return f"run_{arm}_{ft}_M{lM:g}_N{N}_dt{dt:g}"


def one(spec):
    rid, arm, ft, lM, N, dt = spec
    out_json = os.path.join(SCRATCH, tag(arm, ft, lM, N, dt) + ".json")
    log = os.path.join(SCRATCH, f"log_{rid}_{arm}_{ft}_M{lM:g}_dt{dt:g}.out")
    if os.path.exists(out_json):
        return rid, "SKIP (exists)", out_json, 0.0
    t0 = time.time()
    with open(log, "w") as fh:
        p = subprocess.run(["nice", "-n", "19", sys.executable, "-I", "-B", ENGINE,
                            arm, ft, f"{lM:g}", str(N), f"{dt:g}"],
                           stdout=fh, stderr=subprocess.STDOUT, text=True)
    return rid, f"exit {p.returncode}", out_json, time.time() - t0


def main():
    want = set(sys.argv[1:]) or {r[0] for r in RUNS}
    jobs = [r for r in RUNS if r[0] in want]
    print(f"QW7D_G0B_PHASE driver: {len(jobs)} job(s), 3 workers")
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=3) as ex:
        for rid, status, path, wall in ex.map(one, jobs):
            print(f"  {rid}  {status:14s}  wall {wall:7.1f}s  {os.path.basename(path)}"
                  + ("" if os.path.exists(path) else "   [MISSING]"))
    print(f"total wall {time.time() - t0:.0f}s")
    ok = all(os.path.exists(os.path.join(SCRATCH, tag(a, f, l, n, d) + ".json"))
             for _, a, f, l, n, d in jobs)
    print("QW7D_G0B_PHASE RUNS " + ("OK" if ok else "INCOMPLETE"))
    print(TERMINATION)


if __name__ == "__main__":
    main()

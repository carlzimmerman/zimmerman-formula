#!/usr/bin/env python3
"""QW5_G0B_PHASE / qw5_ph_driver.py

Runs the lane's engine over the frozen run set (FROZEN_CRITERIA.md sections 3 and 5.4-5.5)
with a bounded worker pool. Every job is one `qw5_ph_engine.py` subprocess under
`nice -n 19`; stdout/stderr per job goes to `_scratch/log_<tag>.out`.

Run set:
  primary   : MS at log10 M_b = 10.75, both footings, N = 2400, out_dt = 0.002 Gyr
  ladder    : MS at 10.75, both footings, N = 600 / 1200 / 4800 (resolution systematic)
  record    : MS at 10.45 and 11.5, both footings, N = 2400 (gate G2 + the same statistic
              at the masses where the record's R_3 exists)
  harness   : B (null) at 10.45 canonical, N = 2400, the device's own 0.02 Gyr cadence (G1)

    python3 -B qw5_ph_driver.py            # all jobs; skips any whose JSON already exists

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
SCRATCH = os.path.join(HERE, "_scratch")
TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never\n"
               "pooled; adopts nothing; changes no gate word.")

JOBS = [
    ("MS", "canonical", 10.75, 2400, 0.002),
    ("MS", "alt",       10.75, 2400, 0.002),
    ("B",  "canonical", 10.45, 2400, 0.02),
    ("MS", "canonical", 10.45, 2400, 0.002),
    ("MS", "alt",       10.45, 2400, 0.002),
    ("MS", "canonical", 11.5,  2400, 0.002),
    ("MS", "alt",       11.5,  2400, 0.002),
    ("MS", "canonical", 10.75, 1200, 0.002),
    ("MS", "alt",       10.75, 1200, 0.002),
    ("MS", "canonical", 10.75, 4800, 0.002),
    ("MS", "alt",       10.75, 4800, 0.002),
    ("MS", "canonical", 10.75, 600,  0.002),
    ("MS", "alt",       10.75, 600,  0.002),
]
WORKERS = 5


def tag(arm, ft, lM, N, odt):
    return f"{arm}_{ft}_M{lM:g}_N{N}_dt{odt:g}"


def run_one(job):
    arm, ft, lM, N, odt = job
    name = tag(arm, ft, lM, N, odt)
    js = os.path.join(SCRATCH, "run_" + name + ".json")
    if os.path.exists(js) and os.path.getsize(js) > 1000:
        return (name, 0, "cached")
    t0 = time.time()
    with open(os.path.join(SCRATCH, "log_" + name + ".out"), "w") as f:
        p = subprocess.run(["nice", "-n", "19", sys.executable, "-B",
                            os.path.join(HERE, "qw5_ph_engine.py"), arm, ft, str(lM), str(N), str(odt)],
                           stdout=f, stderr=subprocess.STDOUT, cwd=HERE)
    return (name, p.returncode, f"{time.time() - t0:.0f}s")


def main():
    os.makedirs(SCRATCH, exist_ok=True)
    print(f"QW5_G0B_PHASE driver: {len(JOBS)} jobs, {WORKERS} workers", flush=True)
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=WORKERS) as ex:
        for name, rc, dt in ex.map(run_one, JOBS):
            print(f"  {name:36s} exit {rc}  {dt}", flush=True)
    print(f"driver wall {time.time() - t0:.0f}s")
    print(TERMINATION)


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

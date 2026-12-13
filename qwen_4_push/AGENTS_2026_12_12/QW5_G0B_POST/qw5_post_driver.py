#!/usr/bin/env python3
"""QW5_G0B_POST / qw5_post_driver.py

Runs the arm matrix of FROZEN_CRITERIA.md on four workers. The pressure arms need the
frozen first-crossing time of the same cell (t_on = 0.8 t_first), so the `base` stage
(the null arm, control C1) must run first; `cont` then reads
`_scratch/run_B_<footing>_M<logMb>.json`. Logs append to `_scratch/log_<arm>.out`.

    python3 -B qw5_post_driver.py base | cont | all

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
SCR = os.path.join(HERE, "_scratch")
FOOTS = ("canonical", "alt")
MASSES = (9.0, 10.45, 11.5)
TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never\n"
               "pooled; adopts nothing; changes no gate word.")


def one(job):
    arm, ft, M, extra = job
    cmd = [sys.executable, "-B", "qw5_post_engine.py", arm, ft, f"{M:g}"]
    if extra is not None:
        cmd.append(f"{extra!r}")
    t0 = time.time()
    p = subprocess.run(cmd, cwd=HERE, capture_output=True, text=True)
    with open(os.path.join(SCR, f"log_{arm}.out"), "a") as f:
        f.write(p.stdout + p.stderr)
    return arm, ft, M, round(time.time() - t0, 1), p.returncode


def base_jobs():
    return [("B", ft, M, None) for ft in FOOTS for M in MASSES]


def cont_jobs():
    jobs = []
    for arm in ("MS", "MSC", "MSW"):
        for ft in FOOTS:
            for M in MASSES:
                jobs.append((arm, ft, M, None))
    for arm in ("P", "P10"):
        for ft in FOOTS:
            for M in MASSES:
                f = os.path.join(SCR, f"run_B_{ft}_M{M:g}.json")
                tf = json.load(open(f))["meta"]["tf"] if os.path.exists(f) else None
                jobs.append((arm, ft, M, (0.8 * tf if tf else None)))
    return jobs


def run(jobs, workers=4):
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for arm, ft, M, dt, rc in ex.map(one, jobs):
            print(f"  {arm:3s} {ft:9s} M{M:6.2f}: {dt:7.1f}s rc={rc}", flush=True)
    print(f"stage wall {time.time() - t0:.0f}s for {len(jobs)} runs", flush=True)


if __name__ == "__main__":
    stage = sys.argv[1] if len(sys.argv) > 1 else "all"
    os.makedirs(SCR, exist_ok=True)
    if stage in ("base", "all"):
        print("== base stage (null arm)", flush=True)
        run(base_jobs())
    if stage in ("cont", "all"):
        print("== continuation stage", flush=True)
        run(cont_jobs())
    print(TERMINATION)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

#!/usr/bin/env python3
"""MBF5 scheduler (adapted from MBF3's): runs the mbf5_batch job list with at most CAP single-threaded workers under
nice -n 10; skips jobs whose output or log exists (a log means launched). The cap is read each loop from logs/cap.txt
(default 6) and counts every running mbf5_run.py / mbf5_controls.py process of this lane, so a restart never
exceeds it. Usage: python3 mbf5_sched.py [GROUP ...]"""
import argparse
import os
import subprocess
import sys
import time

import mbf5_batch as B
import mbf5_run as R

HERE = os.path.dirname(os.path.abspath(__file__))
CAP = 6


def out_path(d):
    a = R.parser().parse_args(B.tag_args(d))
    suf = "" if d.get("MUT", "0") == "0" else "_MUTATE" + d["MUT"]
    return os.path.join(HERE, "runs", R.tag_of(a) + suf + ".json"), R.tag_of(a) + suf


def running():
    r = subprocess.run(["pgrep", "-f", "mbf5_run.py|mbf5_controls.py"], capture_output=True, text=True)
    return len([x for x in r.stdout.split() if x.strip()])


def cap():
    try:
        return int(open(os.path.join(HERE, "logs", "cap.txt")).read().strip())
    except (OSError, ValueError):
        return CAP


def main():
    groups = sys.argv[1:] or B.ORDER
    J = B.jobs()
    todo = [d for g in groups for d in J[g]]
    mine = []
    os.makedirs(os.path.join(HERE, "logs"), exist_ok=True)
    seen = set()
    while todo or mine:
        mine = [p for p in mine if p.poll() is None]
        if todo and running() < cap():
            d = todo.pop(0)
            path, tag = out_path(d)
            if os.path.exists(path) or tag in seen or os.path.exists(os.path.join(HERE, "logs", tag + ".log")):
                continue
            seen.add(tag)
            env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
                       VECLIB_MAXIMUM_THREADS="1", MBF5_MUTATE=d.get("MUT", "0"))
            print(time.strftime("%H:%M:%S"), "RUN", tag, flush=True)
            log = open(os.path.join(HERE, "logs", tag + ".log"), "w")
            mine.append(subprocess.Popen(["nice", "-n", "10", sys.executable, os.path.join(HERE, "mbf5_run.py")]
                                         + B.tag_args(d), stdout=log, stderr=subprocess.STDOUT, env=env))
            time.sleep(1)
            continue
        time.sleep(5)
    print(time.strftime("%H:%M:%S"), "ALL DONE", flush=True)


if __name__ == "__main__":
    main()

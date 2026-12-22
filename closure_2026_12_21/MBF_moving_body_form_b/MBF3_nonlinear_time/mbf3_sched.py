#!/usr/bin/env python3
"""MBF3 scheduler: runs the mbf3_batch job list with at most CAP compute workers in total (counting the already
running jobs listed in logs/orphans.pids); skips jobs whose output exists or that an orphan is running."""
import os, subprocess, sys, time
import mbf3_batch as B
HERE = os.path.dirname(os.path.abspath(__file__))
CAP = 6
orph = [int(x) for x in open(os.path.join(HERE, "logs", "orphans.pids")).read().split()]
def alive(pid):
    try:
        os.kill(pid, 0); return True
    except OSError:
        return False
def orphan_cmds():
    out = set()
    for pid in orph:
        if alive(pid):
            try:
                out.add(subprocess.run(["ps", "-o", "command=", "-p", str(pid)], capture_output=True, text=True).stdout.strip())
            except Exception:
                pass
    return out
L = B.jobs()
order = ["P1_held1", "P1_held1m", "P1_held2", "P1_req300", "P2_unheld", "P3_conv"]
todo = [d for g in order for d in L[g]]
mine = []
env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
while todo or mine:
    mine = [p for p in mine if p.poll() is None]
    orph = [p for p in orph if alive(p)]
    if todo and len(mine) + len(orph) < CAP:
        d = todo.pop(0)
        if os.path.exists(os.path.join(HERE, "runs", B.tag(d) + ".json")):
            continue
        args = []
        for k, v in d.items():
            args += [f"--{k}", str(v)]
        oc = orphan_cmds()
        if any(" ".join(args) in c for c in oc):
            continue
        print("RUN", " ".join(args), flush=True)
        log = open(os.path.join(HERE, "logs", B.tag(d) + ".log"), "w")
        mine.append(subprocess.Popen(["nice", "-n", "10", sys.executable, os.path.join(HERE, "mbf3_run.py")] + args,
                                     stdout=log, stderr=subprocess.STDOUT, env=env))
        continue
    time.sleep(20)
print("ALL DONE", flush=True)

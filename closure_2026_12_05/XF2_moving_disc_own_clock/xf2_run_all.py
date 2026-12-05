#!/usr/bin/env python3
"""XF2 launcher: runs xf2_runlist.txt with at most --np processes (default 4), each `caffeinate -i nice -n 17`, one
thread; skips finished runs (done.json); a run is resumable from its checkpoint. Logs under work/logs/.
POST HOC, information only. Adopts nothing."""
import os, sys, time, subprocess, shlex, argparse
HERE = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser(); ap.add_argument("--np", type=int, default=4); ap.add_argument("--first", type=int, default=0); ap.add_argument("--last", type=int, default=10 ** 6)
a = ap.parse_args()
lines = [l.strip() for l in open(os.path.join(HERE, "xf2_runlist.txt")) if l.strip()][a.first:a.last]
env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", PYTHONHASHSEED="0")
os.makedirs(os.path.join(HERE, "work", "logs"), exist_ok=True)
run, queue, t0 = [], list(lines), time.time()
while queue or run:
    run = [(p, l) for p, l in run if p.poll() is None]
    while queue and len(run) < a.np:
        l = queue.pop(0); tag = "_".join(x for x in l.replace("--", "").split() if x not in ("cell", "foot", "start", "res"))
        log = open(os.path.join(HERE, "work", "logs", tag + ".log"), "a")
        p = subprocess.Popen(["caffeinate", "-i", "nice", "-n", "17", sys.executable, "-B", os.path.join(HERE, "xf2_hydro.py")] + shlex.split(l), stdout=log, stderr=subprocess.STDOUT, env=env, cwd=HERE)
        run.append((p, l)); print(f"[{time.time() - t0:7.0f}s] start {l}", flush=True)
    time.sleep(5)
print(f"[{time.time() - t0:7.0f}s] all done", flush=True)

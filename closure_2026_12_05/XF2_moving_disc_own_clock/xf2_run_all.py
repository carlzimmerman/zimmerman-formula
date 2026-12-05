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
def tag_of(l):                                                                # the hydro's own tag (xf2_hydro.py)
    t = l.split(); g = lambda k, d=None: t[t.index(k) + 1] if k in t else d
    return (f"{g('--cell')}_{g('--foot')}_{g('--start')}_{g('--res')}" + ("_NOGRAV" if "--nograv" in t else "") + ("_NOWIND" if "--nowind" in t else "")
            + ("_LEGNEG" if g("--legsign", "1").startswith("-") else ""))
def running():                                                               # D5: hydro runs alive (also those of an earlier launcher)
    out = subprocess.run(["ps", "-axo", "command"], capture_output=True, text=True).stdout.splitlines()
    return [x for x in out if "xf2_hydro.py" in x and x.split()[0].endswith(("python3", "python")) or ("xf2_hydro.py" in x and "Python" in x.split()[0])]
run, queue, t0 = [], [l for l in lines if not os.path.exists(os.path.join(HERE, "work", "parts", tag_of(l), "done.json"))], time.time()
alive = running(); queue = [l for l in queue if not any(x.rstrip().endswith(l) for x in alive)]
print(f"queue {len(queue)} runs; already running {len(alive)}", flush=True)
while queue or run:
    run = [(p, l) for p, l in run if p.poll() is None]
    while queue and len(running()) < a.np:
        st = os.statvfs(HERE); free_gb = st.f_bavail * st.f_frsize / 1e9                  # C-N1: floor 157 GB free (decimal)
        if free_gb < 157.0:
            print(f"[{time.time() - t0:7.0f}s] DISK FLOOR: free {free_gb:.1f} GB < 157: no new run started; pausing the launcher", flush=True); sys.exit(7)
        l = queue.pop(0); tag = "_".join(x for x in l.replace("--", "").split() if x not in ("cell", "foot", "start", "res"))
        log = open(os.path.join(HERE, "work", "logs", tag + ".log"), "a")
        p = subprocess.Popen(["caffeinate", "-i", "nice", "-n", "17", sys.executable, "-B", os.path.join(HERE, "xf2_hydro.py")] + shlex.split(l), stdout=log, stderr=subprocess.STDOUT, env=env, cwd=HERE)
        run.append((p, l)); print(f"[{time.time() - t0:7.0f}s] start {l}", flush=True)
    time.sleep(5)
print(f"[{time.time() - t0:7.0f}s] all done", flush=True)

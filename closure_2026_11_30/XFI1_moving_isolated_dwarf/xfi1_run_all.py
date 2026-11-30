#!/usr/bin/env python3
"""XFI1 launcher: at most 4 processes, one thread each, nice 10; PIDs tracked by Popen (no pgrep); checks free disk before each
launch and stops launching under 20 GiB; SIGTERM is forwarded (runs checkpoint and resume on relaunch). Adopts nothing."""
import os, sys, time, shutil, signal, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); NMAX = 4
runs = [l.split() for l in open(os.path.join(HERE, "xfi1_runlist.txt")) if l.strip()]
env = dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
live = {}; stop = {"f": False}; started = {}; WALLCAP = 4 * 3600   # A3: a run unfinished after 4 h is stopped (STALLED)
def term(*_):
    stop["f"] = True
    for p in live.values(): p.send_signal(signal.SIGTERM)
signal.signal(signal.SIGTERM, term)
T0 = time.time(); k = 0
while (k < len(runs) or live) and not (stop["f"] and not live):
    for pid, p in list(live.items()):
        if p.poll() is None and time.time() - started[pid] > WALLCAP and not getattr(p, "_capped", False):
            p.send_signal(signal.SIGTERM); p._capped = True; print(f"[{time.time() - T0:8.0f}s] STALLED (A3, 4 h): SIGTERM pid {pid}", flush=True)
        if p.poll() is not None:
            print(f"[{time.time() - T0:8.0f}s] exit {p.returncode} pid {pid}", flush=True); del live[pid]
    while k < len(runs) and len(live) < NMAX and not stop["f"]:
        free = shutil.disk_usage("/").free / 2 ** 30
        if free < 20:
            print(f"free disk {free:.1f} GiB < 20: no more launches", flush=True); stop["f"] = True; break
        args = runs[k]; k += 1
        name = "_".join(a.strip("-") for a in args).replace(" ", "")
        log = open(os.path.join(HERE, "logs", f"run_{name}.log"), "a")
        p = subprocess.Popen(["nice", "-n", "10", sys.executable, os.path.join(HERE, "xfi1_hydro.py")] + args, stdout=log, stderr=subprocess.STDOUT, env=env, cwd=HERE)
        live[p.pid] = p; started[p.pid] = time.time(); print(f"[{time.time() - T0:8.0f}s] launch {k}/{len(runs)} pid {p.pid}: {' '.join(args)} (free {free:.0f} GiB)", flush=True)
    time.sleep(5)
print(f"all done, wall {time.time() - T0:.0f}s", flush=True)

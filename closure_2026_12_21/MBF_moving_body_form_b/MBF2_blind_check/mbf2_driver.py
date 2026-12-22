#!/usr/bin/env python3
"""Run the MBF2 grid, at most NPAR single-threaded processes at once, each under nice -n 10.
Usage: mbf2_driver.py NPAR JOBFILE RUNDIR  (one 'M footing muK w start [solver options]' per line)."""
import os, sys, subprocess, time

here = os.path.dirname(os.path.abspath(__file__))
npar = int(sys.argv[1]); jobfile = sys.argv[2]; rundir = sys.argv[3]; extra = []
jobs = [l.split() for l in open(os.path.join(here, jobfile)) if l.strip() and not l.startswith("#")]
os.makedirs(os.path.join(here, rundir), exist_ok=True)
env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
           VECLIB_MAXIMUM_THREADS="1")
running = []
for j in jobs:
    M, fo, muK, w, st = j[:5]
    tag = f"M{M}_{fo}_muK{muK}_w{w}_{st}" + "".join(x.strip("-") for x in j[5:])
    out = os.path.join(here, rundir, tag)
    if os.path.exists(out + ".json") or os.path.exists(out + ".log"):
        continue
    while len(running) >= (int(open(os.path.join(here, "npar_" + jobfile)).read()) if os.path.exists(os.path.join(here, "npar_" + jobfile)) else npar):
        running = [p for p in running if p.poll() is None]
        time.sleep(2)
    cmd = ["nice", "-n", "10", sys.executable, os.path.join(here, "mbf2_solver.py"), M, fo, muK, w, st, out] + j[5:] + extra
    running.append(subprocess.Popen(cmd, env=env, stdout=open(out + ".stdout", "w"), stderr=subprocess.STDOUT))
while any(p.poll() is None for p in running):
    time.sleep(5)
print("all done")

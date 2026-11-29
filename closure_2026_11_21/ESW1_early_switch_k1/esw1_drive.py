#!/usr/bin/env python3
"""ESW1 part A driver (FROZEN_CRITERIA.md sections 1.3 and 4): one GPU job at a time (nice -n 19), resumable (finished runs
are files and are skipped; checkpoints inside the byte-identical copy cla4_nbody.py). Order: KA-A3 re-run (H 9.4 seed 0 R0,
moved to runs/rerun_KA_A3/), E3 at 9.4 for seeds 16, 19, 21, 23, then 9.0 seed-major R0, R2, E3 for seeds 1, 3, 6, 8.
No job starts once the summed wall of this lane's A jobs exceeds 7,200 s.   caffeinate -i python3 -B esw1_drive.py
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, time, subprocess, shutil
HERE = os.path.dirname(os.path.abspath(__file__)); RUNS = os.path.join(HERE, "runs"); LOG = os.path.join(HERE, "logs", "nbody.log")
STATUS = os.path.join(HERE, "logs", "status_A.txt"); SPENT = os.path.join(HERE, "logs", "spent_A.json"); BUDGET = 7200.0
spent = json.load(open(SPENT)) if os.path.exists(SPENT) else {"jobs": []}
def tot(): return sum(j["wall"] for j in spent["jobs"])
def status(msg): open(STATUS, "w").write(f"{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} spent {tot():.0f} s | {msg}\n")
CFG = {"R0": (44, "1", 44, "c3"), "R2": (58, "0.444444", 58, "fix"), "E3": (66, "0.296296", 58, "fix")}
def tag(T, s, cid):
    Ng, e, modes, mp = CFG[cid]; return f"cla4_H_T{T:g}_s{s}_N{Ng}_e{float(e):g}_m{modes}" + ("_fix" if mp == "fix" else "")
def job(T, s, cid, lin, dest=None):
    Ng, e, modes, mp = CFG[cid]; f = os.path.join(RUNS, tag(T, s, cid) + ".npz"); fd = os.path.join(dest, tag(T, s, cid) + ".npz") if dest else f
    if os.path.exists(fd): return True
    if tot() > BUDGET:
        with open(LOG, "a") as L: L.write(f"BUDGET: not starting H {T} s{s} {cid}\n")
        status(f"BUDGET reached; not starting H {T} s{s} {cid}"); return False
    status(f"running H T{T} s{s} {cid}"); t = time.time()
    with open(LOG, "a") as L:
        r = subprocess.run(["nice", "-n", "19", sys.executable, "-B", os.path.join(HERE, "cla4_nbody.py"), "H", str(T), str(s), str(Ng), e,
                            f"{lin:.3f}", str(modes), "0", mp], stdout=L, stderr=subprocess.STDOUT, cwd=HERE)
        w = time.time() - t; L.write(f"[driver] H {T} s{s} {cid} exit {r.returncode} wall {w:.0f} s (lane A jobs total {tot() + w:.0f} s)\n")
    spent["jobs"].append(dict(job=f"H T{T} s{s} {cid}" + (" (KA-A3 re-run)" if dest else ""), wall=w, exit=r.returncode)); json.dump(spent, open(SPENT, "w"), indent=1)
    if r.returncode == 3: raise SystemExit(f"job stopped by SIGTERM (checkpoint saved) {T} {s} {cid}")
    if r.returncode != 0: raise SystemExit(f"job failed {T} {s} {cid}")
    if dest: os.makedirs(dest, exist_ok=True); shutil.move(f, fd)
    return True
T0 = time.time(); ok = True
jobs = [lambda: job(9.4, 0, "R0", 9.224, dest=os.path.join(RUNS, "rerun_KA_A3"))]
jobs += [lambda s=s: job(9.4, s, "E3", 9.224) for s in (16, 19, 21, 23)]
jobs += [lambda s=s, c=c: job(9.0, s, c, 8.824) for s in (1, 3, 6, 8) for c in ("R0", "R2", "E3")]
for j in jobs:
    if not ok: break
    ok = j()
status(f"DRIVER DONE (ok={ok}) driver wall {time.time() - T0:.0f} s")
with open(LOG, "a") as L: L.write(f"[driver] DONE ok={ok} driver wall {time.time() - T0:.0f} s, jobs total {tot():.0f} s\n")

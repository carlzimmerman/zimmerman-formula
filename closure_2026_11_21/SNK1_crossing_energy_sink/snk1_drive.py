#!/usr/bin/env python3
"""SNK1 driver (FROZEN_CRITERIA.md section 2 order): one GPU job at a time (nice -n 19), resumable (finished runs are files
and are skipped; checkpoints inside snk1_nbody.py). No job starts once the summed wall of this lane's jobs exceeds 7,800 s.
   caffeinate -i python3 -B snk1_drive.py   (run detached, after ESW1 part B has ended)
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, time, subprocess
from snk1_common import HERE, RUNS, CFG, LIN, path
LOG = os.path.join(HERE, "logs", "nbody.log"); STATUS = os.path.join(HERE, "logs", "status.txt"); SPENT = os.path.join(HERE, "logs", "spent.json")
BUDGET = 16000.0   # AMENDMENTS.md A1(a)
spent = json.load(open(SPENT)) if os.path.exists(SPENT) else {"jobs": []}
def tot(): return sum(j["wall"] for j in spent["jobs"])
def status(msg): open(STATUS, "w").write(f"{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} spent {tot():.0f} s | {msg}\n")
def job(T, s, cid, sink=None, k=2):
    f = path(T, s, cid, sink, k)
    if os.path.exists(f): return True
    if tot() > BUDGET:
        with open(LOG, "a") as L: L.write(f"BUDGET: not starting {T} s{s} {cid} sink {sink} k {k}\n")
        status(f"BUDGET reached; not starting {T} s{s} {cid} sink {sink}"); return False
    Ng, e, modes, mp = CFG[cid]
    args = ["nice", "-n", "19", sys.executable, "-B", os.path.join(HERE, "snk1_nbody.py"), "H", str(T), str(s), str(Ng), e, f"{LIN[T]:.3f}", str(modes), "0", mp]
    if sink is not None: args += [f"{sink:g}", str(k)]
    status(f"running {T} s{s} {cid} sink {sink} k {k}"); t = time.time()
    with open(LOG, "a") as L:
        r = subprocess.run(args, stdout=L, stderr=subprocess.STDOUT, cwd=HERE); w = time.time() - t
        L.write(f"[driver] {T} s{s} {cid} sink {sink} k {k} exit {r.returncode} wall {w:.0f} s (lane jobs total {tot() + w:.0f} s)\n")
    spent["jobs"].append(dict(job=f"{T} s{s} {cid} sink {sink} k {k}", wall=w, exit=r.returncode)); json.dump(spent, open(SPENT, "w"), indent=1)
    if r.returncode == 3: raise SystemExit("job stopped by SIGTERM (checkpoint saved)")
    if r.returncode != 0: raise SystemExit(f"job failed {T} {s} {cid} {sink}")
    return True
T0 = time.time(); ok = True
def stage(items):
    global ok
    for it in items:
        if not ok: return
        ok = it()
stage([lambda: job(9.4, 0, "R2", 0.0)])                                                                  # 1 KA0
# AMENDMENTS.md A1(b): eps 0.5 everywhere first, checks, then eps 0.25, then eps_mid
stage([lambda s=s: job(9.4, s, "R2", 0.5) for s in (0, 8, 19)])                                         # 2
stage([lambda s=s, e=e: job(9.0, s, "R2", e) for s in (1, 3, 6) for e in (None, 0.5)])                  # 3
stage([lambda e=e: job(10.45, 0, "R2", e) for e in (None, 0.5)])                                        # 4
stage([lambda: job(9.4, 0, "E3", 0.5)])                                                                  # 5
stage([lambda T=T, s=s, e=e, k=k: job(T, s, "R2", e, k) for (e, k) in ((-0.25, 2), (0.5, 1)) for T, s in ((9.4, 0), (9.0, 1))])  # 6
stage([lambda T=T, s=s: job(T, s, "R2", 0.25) for T, s in ((9.4, 0), (9.4, 8), (9.4, 19), (9.0, 1), (9.0, 3), (9.0, 6), (10.45, 0))])  # 7
if ok:                                                                                                   # 8 eps_mid
    r = subprocess.run([sys.executable, "-B", os.path.join(HERE, "snk1_emid.py")], capture_output=True, text=True, cwd=HERE)
    with open(LOG, "a") as L: L.write(f"[driver] emid: {r.stdout.strip()} {r.stderr.strip()}\n")
    em = json.load(open(os.path.join(HERE, "snk1_emid.json")))["eps_mid"]
    stage([lambda T=T, s=s: job(T, s, "R2", em) for T, s in ((9.4, 0), (9.4, 8), (9.4, 19), (9.0, 1), (9.0, 3), (9.0, 6), (10.45, 0))])
    stage([lambda e=e: job(9.4, 0, "E3", e) for e in (0.25, em)])                                       # 9
status(f"DRIVER DONE (ok={ok}) driver wall {time.time() - T0:.0f} s")
with open(LOG, "a") as L: L.write(f"[driver] DONE ok={ok} driver wall {time.time() - T0:.0f} s, jobs total {tot():.0f} s\n")

#!/usr/bin/env python3
"""CLA4 driver (FROZEN_CRITERIA.md section 2 order): one GPU job at a time (nice -n 19), resumable (finished runs are
files and are skipped; checkpoints inside cla4_nbody.py). Budget: no job starts once the summed wall of this lane's jobs
exceeds 12,000 s.   caffeinate -i python3 -B cla4_drive.py   (run detached)
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, time, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); RUNS = os.path.join(HERE, "runs"); LOG = os.path.join(HERE, "logs", "nbody.log")
STATUS = os.path.join(HERE, "logs", "status.txt"); SPENT = os.path.join(HERE, "logs", "spent.json"); BUDGET = 12000.0
spent = json.load(open(SPENT)) if os.path.exists(SPENT) else {"jobs": []}
def tot(): return sum(j["wall"] for j in spent["jobs"])
def status(msg):
    open(STATUS, "w").write(f"{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} spent {tot():.0f} s | {msg}\n")
# id -> (N_g, epsfac, modes, map)
CFG = {"R0": (44, "1", 44, "c3"), "R1": (50, "0.666667", 50, "c3"), "R2c3": (58, "0.444444", 58, "c3"), "R2": (58, "0.444444", 58, "fix"),
       "N2a": (73, "0.444444", 58, "fix"), "N2b": (92, "0.444444", 58, "fix"), "N1b": (80, "0.666667", 50, "c3"),
       "E3": (66, "0.296296", 58, "fix"), "E4": (76, "0.197531", 58, "fix"), "M": (58, "0.444444", 44, "fix"), "F0": (44, "0.444444", 44, "c3")}
def tag(kind, T, s, Ng, e, modes, heat, mp):
    return f"cla4_{kind}_T{T:g}_s{s}_N{Ng}_e{float(e):g}_m{modes}" + (f"_h{heat:g}" if heat > 0 else "") + ("_fix" if mp == "fix" else "")
def job(kind, T, s, cid, lin, heat=0.0):
    Ng, e, modes, mp = CFG[cid]; f = os.path.join(RUNS, tag(kind, T, s, Ng, e, modes, heat, mp) + ".npz")
    if os.path.exists(f): return True
    if tot() > BUDGET:
        with open(LOG, "a") as L: L.write(f"BUDGET: not starting {kind} {T} s{s} {cid} heat {heat}\n")
        status(f"BUDGET reached; not starting {kind} {T} s{s} {cid}"); return False
    status(f"running {kind} T{T} s{s} {cid} heat {heat}"); t = time.time()
    with open(LOG, "a") as L:
        r = subprocess.run(["nice", "-n", "19", sys.executable, "-B", os.path.join(HERE, "cla4_nbody.py"), kind, str(T), str(s), str(Ng), e,
                            f"{lin:.3f}", str(modes), f"{heat:g}", mp], stdout=L, stderr=subprocess.STDOUT, cwd=HERE)
        w = time.time() - t
        L.write(f"[driver] {kind} {T} s{s} {cid} heat {heat} exit {r.returncode} wall {w:.0f} s (lane jobs total {tot() + w:.0f} s)\n")
    spent["jobs"].append(dict(job=f"{kind} T{T} s{s} {cid} heat {heat}", wall=w, exit=r.returncode)); json.dump(spent, open(SPENT, "w"), indent=1)
    if r.returncode == 3: raise SystemExit(f"job stopped by SIGTERM (checkpoint saved) {kind} {T} {s} {cid}")
    if r.returncode != 0: raise SystemExit(f"job failed {kind} {T} {s} {cid}")
    return True
def iso(cfg):
    f = os.path.join(RUNS, f"cla4_iso_{cfg}.npz")
    if os.path.exists(f): return True
    if tot() > BUDGET: status(f"BUDGET reached; not starting iso {cfg}"); return False
    status(f"running isolated {cfg}"); t = time.time()
    with open(LOG, "a") as L:
        r = subprocess.run(["nice", "-n", "19", sys.executable, "-B", os.path.join(HERE, "cla4_isolated.py"), cfg], stdout=L, stderr=subprocess.STDOUT, cwd=HERE)
        w = time.time() - t; L.write(f"[driver] iso {cfg} exit {r.returncode} wall {w:.0f} s\n")
    spent["jobs"].append(dict(job=f"iso {cfg}", wall=w, exit=r.returncode)); json.dump(spent, open(SPENT, "w"), indent=1)
    if r.returncode != 0: raise SystemExit(f"iso failed {cfg}")
    return True

T0 = time.time(); ok = True; LIN = 9.224
def stage(items):
    global ok
    for it in items:
        if not ok: return
        ok = it()
stage([lambda s=s, c=c: job("H", 9.4, s, c, LIN) for s in (0, 8, 16) for c in ("R0", "R2", "N2b")])            # (i)
# AMENDMENTS.md A2 (before any graded number): reordered so the continuum ladder runs before the extra seeds; the unheated
# S N x 4 run (reported only) moves to the end.
stage([lambda c=c, h=h: job("S", 9.4, 0, c, 9.4, h) for c, h in (("R0", 0.0), ("R2", 0.0), ("R0", 1.0), ("R2", 1.0), ("N2b", 1.0))])  # (ii)
stage([lambda c=c: iso(c) for c in ("I2", "I2x4", "I0", "C2", "C2x4")])                                         # (iii)
# AMENDMENTS.md A3 (POST HOC): A2's swap reverted: the extra seeds (iv) run before the continuum ladder (v-a), the frozen order.
stage([lambda s=s, c=c: job("H", 9.4, s, c, LIN) for s in (19, 21, 23) for c in ("R0", "R2", "N2b")])          # (iv)
stage([lambda s=s, c=c: job("H", 9.4, s, c, LIN) for c in ("E3", "E4", "N2a", "M", "R2c3") for s in (0, 8, 16)])  # (v-a)
stage([lambda s=s, c=c: job("H", 9.4, s, c, LIN) for c in ("R1", "N1b", "F0") for s in (0, 8, 16)])           # (v-b)
stage([lambda: job("S", 9.4, 0, "N2b", 9.4, 0.0)])                                                             # S N x 4 (reported)
stage([lambda s=s, c=c: job("H", 9.0, s, c, 8.824) for s in (1, 2, 5) for c in ("R0", "R2", "N2b")])           # (vi) reported only
status(f"DRIVER DONE (ok={ok}) driver wall {time.time() - T0:.0f} s")
with open(LOG, "a") as L: L.write(f"[driver] DONE ok={ok} driver wall {time.time() - T0:.0f} s, jobs total {tot():.0f} s\n")

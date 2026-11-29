#!/usr/bin/env python3
"""EFD1 part-A driver (FROZEN_CRITERIA.md section 2): KA-0, the 10.45 A = 0 control, then A3, A2, A1 with the stop rule
(the next smaller amplitude runs only if the previous delivers on a footing; decided by efd1_gradeA.py --decide), then the
giants twin MU-G. One GPU job at a time (nice -n 19), resumable (finished runs are files; checkpoints in efd1_nbody.py).
Budget: no job starts once the summed wall of this lane's part-A jobs exceeds 9,000 s.
  caffeinate -i python3 -s -E -B efd1_drive.py   (run detached)
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, time, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); RUNS = os.path.join(HERE, "runs"); LOG = os.path.join(HERE, "logs", "nbody.log")
STATUS = os.path.join(HERE, "logs", "status_A.txt"); SPENT = os.path.join(HERE, "logs", "spent_A.json"); BUDGET = 9000.0
DES = json.load(open(os.path.join(HERE, "efd1_design.json"))); KB = DES["k_b"]; S45 = DES["draw_10p45"]
CLA4R = os.path.join(HERE, "..", "CLA4_relaxation_or_physics", "runs"); ESW1R = os.path.join(HERE, "..", "ESW1_early_switch_k1", "runs")
spent = json.load(open(SPENT)) if os.path.exists(SPENT) else {"jobs": []}
def tot(): return sum(j["wall"] for j in spent["jobs"])
def status(msg): open(STATUS, "w").write(f"{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} spent {tot():.0f} s | {msg}\n")
CFG = {"R2": (58, "0.444444", 58, "fix"), "E3": (66, "0.296296", 58, "fix")}
LIN = {9.4: 9.224, 9.0: 8.824, 10.45: 10.274}
def tag(T, s, cid, A, kb):
    Ng, e, modes, mp = CFG[cid]
    return f"cla4_H_T{T:g}_s{s}_N{Ng}_e{float(e):g}_m{modes}_fix" + (f"_bA{A:g}_kb{kb:g}" if A > 0 else "")
def have(T, s, cid, A, kb):
    t = tag(T, s, cid, A, kb) + ".npz"
    if os.path.exists(os.path.join(RUNS, t)): return True
    if A == 0 and not (T == 9.4 and s == 0 and cid == "R2"):          # A = 0 controls from CLA4 / ESW1 (KA-0 is re-run here)
        return any(os.path.exists(os.path.join(d, t)) for d in (CLA4R, ESW1R))
    return False
def job(T, s, cid, A, kb, label):
    if have(T, s, cid, A, kb): return True
    if tot() > BUDGET:
        with open(LOG, "a") as L: L.write(f"BUDGET: not starting {label}\n")
        status(f"BUDGET reached; not starting {label}"); return False
    Ng, e, modes, mp = CFG[cid]; status(f"running {label}"); t = time.time()
    with open(LOG, "a") as L:
        r = subprocess.run(["nice", "-n", "19", sys.executable, "-s", "-E", "-B", os.path.join(HERE, "efd1_nbody.py"), "H", str(T), str(s), str(Ng), e,
                            f"{LIN[T]:.3f}", str(modes), "0", mp, f"{A:g}", f"{kb:g}", "4"], stdout=L, stderr=subprocess.STDOUT, cwd=HERE)
        w = time.time() - t; L.write(f"[driver] {label} exit {r.returncode} wall {w:.0f} s (lane part-A jobs total {tot() + w:.0f} s)\n")
    spent["jobs"].append(dict(job=label, wall=w, exit=r.returncode)); json.dump(spent, open(SPENT, "w"), indent=1)
    if r.returncode == 3: raise SystemExit(f"job stopped by SIGTERM (checkpoint saved): {label}")
    if r.returncode != 0: raise SystemExit(f"job failed: {label}")
    return True
def amplitude(nm):
    A = DES["A"][nm]; d90 = DES["prescreen"][nm]["draws_9p0"]; ok = True
    items = [(9.4, s, "R2", A, KB) for s in (0, 8, 19)]
    for s in d90:
        items += [(9.0, s, "R2", 0.0, KB), (9.0, s, "R2", A, KB)]          # a missing A = 0 control first
    items += [(10.45, S45, "R2", A, KB), (9.4, 0, "E3", A, KB)]
    for T, s, cid, a, kb in items:
        ok = ok and job(T, s, cid, a, kb, f"{nm if a > 0 else 'A0'} T{T} s{s} {cid} A {a:g}")
    return ok
def delivers(nm):
    r = subprocess.run([sys.executable, "-s", "-E", "-B", os.path.join(HERE, "efd1_gradeA.py"), "--decide", nm], capture_output=True, text=True, cwd=HERE)
    with open(LOG, "a") as L: L.write(f"[driver] decide {nm}: {r.stdout.strip()} {r.stderr.strip()[-300:]}\n")
    if r.returncode != 0: raise SystemExit(f"decide failed for {nm} (rerun the driver once the grader works)")
    return r.stdout.strip().endswith("DELIVERS")
T0 = time.time(); ok = True
ok = job(9.4, 0, "R2", 0.0, KB, "KA-0 T9.4 s0 R2 A 0")
ok = ok and job(10.45, S45, "R2", 0.0, KB, f"A0 T10.45 s{S45} R2 A 0")
for nm in ("A3", "A2", "A1"):
    if not ok: break
    ok = amplitude(nm)
    if not ok or not delivers(nm): break
if ok or tot() <= BUDGET:
    job(10.45, S45, "R2", DES["A"]["A3"], 0.0, f"MU-G T10.45 s{S45} R2 A3 f=1")
status(f"DRIVER DONE (ok={ok}) driver wall {time.time() - T0:.0f} s")
with open(LOG, "a") as L: L.write(f"[driver] DONE ok={ok} driver wall {time.time() - T0:.0f} s, part-A jobs total {tot():.0f} s\n")

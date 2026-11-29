#!/usr/bin/env python3
"""CLA3 driver (FROZEN_CRITERIA.md 1.1-1.3, 5): offset-corrected draws (input mass T - 0.176), CLA2's linear pre-screen,
one production run per passing draw, the 9.4 softening ladder, in the frozen order; one GPU job at a time (nice -n 19),
resumable (finished runs are files and are skipped; checkpoints inside cla3_nbody.py). Every draw goes to draws.json.
Budget: no job starts once the summed wall of this lane's jobs exceeds 12,000 s.
  caffeinate -i python3 -B cla3_drive.py   (run detached)
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, time, subprocess
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); RUNS = os.path.join(HERE, "runs"); LOG = os.path.join(HERE, "logs", "nbody.log")
STATUS = os.path.join(HERE, "logs", "status.txt"); SPENT = os.path.join(HERE, "logs", "spent.json")
S = json.load(open(os.path.join(HERE, "cla3_setup.json"))); FB, XS = S["FB_ref"], S["XS"]; RHO0 = S["rho_ta"]["0.0"]
DELTA = 0.176; WIN = 0.35; LADWIN = 0.15; MAXPROD = 24; MAXPRE = 100; BUDGET = 12000.0
RUNGS = [(44, "1"), (50, "0.666667"), (58, "0.444444")]
DR = os.path.join(HERE, "draws.json")
draws = json.load(open(DR)) if os.path.exists(DR) else {}
spent = json.load(open(SPENT)) if os.path.exists(SPENT) else {"jobs": []}
def save():
    json.dump(draws, open(DR, "w"), indent=1, default=str); json.dump(spent, open(SPENT, "w"), indent=1)
def tot(): return sum(j["wall"] for j in spent["jobs"])
def status(msg):
    open(STATUS, "w").write(f"{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} spent {tot():.0f} s | {msg}\n")
def fname(kind, T, s, Ng, e): return os.path.join(RUNS, f"cla3_{kind}_T{T:g}_s{s}_N{Ng}_e{float(e):g}.npz")
def run(kind, T, s, Ng, e, lin):
    f = fname(kind, T, s, Ng, e)
    if os.path.exists(f): return True
    if tot() > BUDGET:
        with open(LOG, "a") as L: L.write(f"BUDGET: not starting {kind} {T} {s} {Ng} {e}\n")
        status(f"BUDGET reached; not starting {kind} {T} s{s} N{Ng} e{e}"); return False
    status(f"running {kind} T{T} s{s} N{Ng} e{e} input {lin:.3f}")
    t = time.time()
    with open(LOG, "a") as L:
        r = subprocess.run(["nice", "-n", "19", sys.executable, "-B", os.path.join(HERE, "cla3_nbody.py"), kind, str(T), str(s), str(Ng), e, f"{lin:.3f}"],
                           stdout=L, stderr=subprocess.STDOUT, cwd=HERE)
        w = time.time() - t
        L.write(f"[driver] {kind} {T} {s} {Ng} {e} exit {r.returncode} wall {w:.0f} s (lane jobs total {tot() + w:.0f} s)\n")
    spent["jobs"].append(dict(job=f"{kind} T{T} s{s} N{Ng} e{e}", wall=w, exit=r.returncode)); save()
    if r.returncode != 0: raise SystemExit(f"job failed {kind} {T} {s} {Ng} {e}")
    return True
def mass(f):
    z = np.load(f, allow_pickle=True); meta = z["meta"].item(); sn = z["snaps"].item()["z0.0"]; m = meta["mass"]
    r = np.sqrt(((sn["x"] - sn["c"]) ** 2).sum(1)); o = np.argsort(r); rs = r[o]; M = np.cumsum(m[o]) + sn["Mbt"]
    w = np.where(M / (4 * math.pi / 3 * rs ** 3) >= RHO0)[0]
    if w.size == 0: return float("nan"), 0, float(meta["wall_s"])
    i = w.max(); return math.log10((1 - FB) * M[i] / XS), int(i + 1), float(meta["wall_s"])

PRE_IN = (0.25, 0.35, 0.5, 0.7, 0.85); PRE_OUT = 1.15
_SRC = open(os.path.join(HERE, "cla3_nbody.py")).read(); _IC = _SRC[:_SRC.index('elif kind == "R":')].replace(
    'if os.path.exists(OUTF): print("exists", OUTF); sys.exit(0)', "")
def prescreen(T, s, lin):
    argv = sys.argv; sys.argv = ["x", "H", str(T), str(s), "44", "1", f"{lin:.3f}"]
    g = {"__file__": os.path.join(HERE, "cla3_nbody.py"), "__name__": "ic"}
    try: exec(_IC + "\n    pass\n", g)
    finally: sys.argv = argv
    Fc, Kk, RL, Ng, dt = g["Fc"], g["Kk"], g["RL"], g["Ng"], g["dt_"]
    W = lambda x: np.where(x > 1e-6, 3 * (np.sin(x) - x * np.cos(x)) / np.maximum(x, 1e-6) ** 3, 1.0)
    prof = {f: float(np.real(np.sum(Fc * W(Kk * RL * f))) / Ng ** 3) / dt for f in PRE_IN + (PRE_OUT,)}
    ok = all(prof[f] >= 1.0 for f in PRE_IN) and prof[PRE_OUT] < 1.0
    return ok, {str(k): v for k, v in prof.items()}

def inwin(T):
    D = draws.get(f"{T:g}", {})
    return [int(s) for s, v in D.items() if v.get("in_window")]
def produce(T, quota):
    lin = round(T - DELTA, 3); key = f"{T:g}"; D = draws.setdefault(key, {})
    s = 0
    while len(inwin(T)) < quota and s < MAXPRE and sum(1 for v in D.values() if "logMb" in v) < MAXPROD:
        ent = D.setdefault(str(s), {})
        if "pre_pass" not in ent:
            ok, prof = prescreen(T, s, lin); ent.update(input_logM=lin, pre_pass=bool(ok), pre_profile_over_dt=prof); save()
        if ent["pre_pass"] and "logMb" not in ent:
            if not run("H", T, s, 44, "1", lin): return False
            lr, nr, w = mass(fname("H", T, s, 44, "1"))
            ent.update(logMb=lr, N_rta=nr, wall=w, in_window=bool(np.isfinite(lr) and abs(lr - T) <= WIN and nr >= 1000),
                       gate010=bool(np.isfinite(lr) and abs(lr - T) <= 0.10 and nr >= 1000)); save()
            status(f"{key} draw {s}: logMb {lr:.3f} N {nr}; in-window {len(inwin(T))}")
        s += 1
    draws[key + "_summary"] = dict(in_window=sorted(inwin(T)), draws_examined=s); save()
    return True
def ladder_seeds():
    D = draws["9.4"]; cand = [(int(s), v["logMb"]) for s, v in D.items() if v.get("in_window")]
    cand.sort(); near = [s for s, l in cand if abs(l - 9.4) <= LADWIN]
    if len(near) >= 3: return near[:3]
    return [s for s, l in sorted(cand, key=lambda t: abs(t[1] - 9.4))[:3]]

T0 = time.time()
ok = produce(9.4, 8)
if ok:
    seeds = ladder_seeds(); draws["ladder_seeds"] = seeds; save()
    for sd in seeds:
        for Ng, e in RUNGS[1:]:
            if not run("H", 9.4, sd, Ng, e, round(9.4 - DELTA, 3)): ok = False; break
        if not ok: break
if ok: ok = produce(9.0, 6)
if ok: ok = produce(9.4, 10)
if ok: ok = produce(9.0, 8)
if ok: run("S", 9.4, 0, 58, "0.444444", 9.4)
status(f"DRIVER DONE (ok={ok}) driver wall {time.time() - T0:.0f} s")
with open(LOG, "a") as L: L.write(f"[driver] DONE ok={ok} driver wall {time.time() - T0:.0f} s, jobs total {tot():.0f} s\n")

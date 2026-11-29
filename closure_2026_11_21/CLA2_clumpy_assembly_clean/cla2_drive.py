#!/usr/bin/env python3
"""CLA2 driver (FROZEN_CRITERIA.md section 1.3-1.5): pilot gate -> production gate per draw, in the frozen order,
one GPU job at a time (nice -n 19), resumable (finished runs are files and are skipped). Every draw goes to draws.json.
  python3 -B cla2_drive.py   (run detached)
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, time, subprocess
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); RUNS = os.path.join(HERE, "runs"); LOG = os.path.join(HERE, "logs", "nbody.log")
S = json.load(open(os.path.join(HERE, "cla2_setup.json"))); FB, XS = S["FB_ref"], S["XS"]; RHO0 = S["rho_ta"]["0.0"]
QUOTA = [(9.4, 5), (10.45, 5), (9.0, 3), (10.9, 2)]; MAXDRAW = 16; PILOT_GATE = 0.08; PROD_GATE = 0.10
BUDGET = 7000.0                                   # s of wall after which no new job starts
T0 = time.time(); DR = os.path.join(HERE, "draws.json")
draws = json.load(open(DR)) if os.path.exists(DR) else {}
def save(): json.dump(draws, open(DR, "w"), indent=1, default=str)
def fname(kind, lM, s, Ng, e, lam=0.0): return os.path.join(RUNS, f"cla2_{kind}_M{lM:g}_s{s}_N{Ng}_e{e:g}" + (f"_l{lam:+.3f}" if lam != 0 else "") + ".npz")
def run(kind, lM, s, Ng, e, lam=0.0):
    f = fname(kind, lM, s, Ng, e, lam)
    if os.path.exists(f): return True
    if time.time() - T0 > BUDGET:
        with open(LOG, "a") as L: L.write(f"BUDGET: not starting {kind} {lM} {s} {Ng} {e}\n")
        return False
    t = time.time()
    with open(LOG, "a") as L:
        r = subprocess.run(["nice", "-n", "19", sys.executable, "-B", os.path.join(HERE, "cla2_nbody.py"), kind, str(lM), str(s), str(Ng), str(e), f"{lam:.3f}"],
                           stdout=L, stderr=subprocess.STDOUT, cwd=HERE)
        L.write(f"[driver] {kind} {lM} {s} {Ng} {e} exit {r.returncode} wall {time.time() - t:.0f} s (lane {time.time() - T0:.0f} s)\n")
    if r.returncode != 0: raise SystemExit(f"job failed {kind} {lM} {s} {Ng} {e}")
    return True
def mass(f):
    z = np.load(f, allow_pickle=True); meta = z["meta"].item(); sn = z["snaps"].item()["z0.0"]; m = meta["mass"]
    r = np.sqrt(((sn["x"] - sn["c"]) ** 2).sum(1)); o = np.argsort(r); rs = r[o]; M = np.cumsum(m[o]) + sn["Mbt"]
    w = np.where(M / (4 * math.pi / 3 * rs ** 3) >= RHO0)[0]
    if w.size == 0: return float("nan"), 0, float(meta["wall_s"])          # no turnaround region at all: gate fails
    i = w.max()
    return math.log10((1 - FB) * M[i] / XS), int(i + 1), float(meta["wall_s"])

NIT = 1
PRE_IN = (0.25, 0.35, 0.5, 0.7, 0.85); PRE_OUT = 1.15; MAXPRE = 80
_SRC = open(os.path.join(HERE, "cla2_nbody.py")).read(); _IC = _SRC[:_SRC.index('elif kind == "R":')].replace(
    'if os.path.exists(OUTF): print("exists", OUTF); sys.exit(0)', "")
def prescreen(lM, s):
    """A2: linear top-hat profile of the constrained field about the centre (production grid N_g 44)."""
    argv = sys.argv; sys.argv = ["x", "H", str(lM), str(s), "44", "1"]
    g = {"__file__": os.path.join(HERE, "cla2_nbody.py"), "__name__": "ic"}
    try: exec(_IC + "\n    pass\n", g)
    finally: sys.argv = argv
    Fc, Kk, RL, Ng, dt = g["Fc"], g["Kk"], g["RL"], g["Ng"], g["dt_"]
    W = lambda x: np.where(x > 1e-6, 3 * (np.sin(x) - x * np.cos(x)) / np.maximum(x, 1e-6) ** 3, 1.0)
    prof = {f: float(np.real(np.sum(Fc * W(Kk * RL * f))) / Ng ** 3) / dt for f in PRE_IN + (PRE_OUT,)}
    ok = all(prof[f] >= 1.0 for f in PRE_IN) and prof[PRE_OUT] < 1.0
    return ok, {str(k): v for k, v in prof.items()}

conv_done = False
for lM, q in QUOTA:
    key = f"{lM:g}"; D = draws.setdefault(key, {})
    passed = [int(s) for s, v in D.items() if v.get("prod_pass")]
    s = 0
    npil = sum(1 for v in D.values() if "prod_pass" in v)
    while len(passed) < q and s < MAXPRE and npil < MAXDRAW:
        ent = D.setdefault(str(s), {})
        if "pre_pass" not in ent:
            ok, prof = prescreen(lM, s); ent.update(pre_pass=bool(ok), pre_profile_over_dt=prof); save()
        if not ent["pre_pass"] or "prod_pass" in ent: s += 1; continue
        if "prod_pass" not in ent:                          # A4: iterate the constraint at production resolution
            npil += 1; its = ent.setdefault("prod_iters", [])
            lam = its[-1]["next_lam"] if its else 0.0; okr = False
            if its and its[-1].get("pass"): okr = True
            while not okr and len(its) < NIT:
                if not run("H", lM, s, 44, 1, lam): raise SystemExit("budget")
                lr, nr, w = mass(fname("H", lM, s, 44, 1, lam))
                okr = bool(np.isfinite(lr) and abs(lr - lM) <= PROD_GATE and nr >= 1000)
                nxt = round(lam - (lr - lM), 3) if np.isfinite(lr) else None
                its.append(dict(lam=lam, logMb=lr, N_rta=nr, wall=w, **{"pass": okr}, next_lam=nxt)); save()
                if okr or nxt is None or nr < 200: break
                lam = nxt
            ent.update(lam=its[-1]["lam"], prod_logMb=its[-1]["logMb"], prod_N_rta=its[-1]["N_rta"], prod_pass=okr); save()
            if okr: passed.append(s)
        s += 1
    draws[key + "_summary"] = dict(passed=sorted(passed), draws_used=s); save()
    run("S", lM, 0, 44, 1)
    if lM == 9.4 and not conv_done:
        for sd in sorted(passed)[:2]:
            lam = D[str(sd)]["lam"]; run("H", 9.4, sd, 55, 1, lam); run("H", 9.4, sd, 44, 0.666667, lam)
        conv_done = True
run("R", 10.45, 0, 40, 1)
with open(LOG, "a") as L: L.write(f"[driver] ALL DONE lane wall {time.time() - T0:.0f} s\n")

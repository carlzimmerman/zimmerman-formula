#!/usr/bin/env python3
"""NGX1 search: the parametric grid (every member, every row, every variant) and the spline searches (S, S+).

Run:  nice -n 15 python3 -B ngx1_search.py [--workers 4]        (NGX1_MUTATE=1 for the MUTATE pass: K1 only, see ngx1_controls.py)
Checkpoints: work/*.json (one per job; a finished job is skipped on restart).  Preemptible: SIGTERM finishes the
current evaluation, writes the checkpoint and exits.  kappa = 1/2 and 5.41 FITTED.  Footings never pooled."""
import os, sys, json, math, time, signal
import numpy as np
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
WORK = os.path.join(HERE, "work"); os.makedirs(WORK, exist_ok=True)
VARS = ("E0", "E-A", "E-B")
SUB = {"P": ("R1", "R2", "R3", "R4", "R5", "R6", "R7"), "R1-R4": ("R1", "R2", "R3", "R4"),
       "noR1": ("R2", "R3", "R4", "R5", "R6", "R7")}
STOP = {"flag": False}
signal.signal(signal.SIGTERM, lambda *a: STOP.__setitem__("flag", True))

def slim(g):
    out = {"T": g["T"], "all_ok": g["all_ok"], "rows": {}}
    for k, v in g["rows"].items():
        out["rows"][k] = {kk: vv for kk, vv in v.items()}
    return out

def grid_job(foot):
    import ngx1_core as C
    path = os.path.join(WORK, f"grid_{foot}.json")
    if os.path.exists(path): return path
    res = []
    for name, ln in C.PARAMETRIC():
        for f in C.FGRID:
            m = C.Member(name, ln, f)
            base = C.grade(m, foot, "E0", rows=("R2", "R3", "R4"))
            arm = C.grade(m, foot, "E0", rows=("R4",), armA=True)["rows"]["R4"]
            row = dict(name=name, f=float(f), R2=base["rows"]["R2"], R3=base["rows"]["R3"], R4=base["rows"]["R4"],
                       R4A=arm, var={})
            for var in VARS:
                g = C.grade(m, foot, var, rows=("R1", "R5", "R6", "R7"))
                row["var"][var] = g["rows"]
            res.append(row)
            if STOP["flag"]: return None
    C.jdump(path, dict(foot=foot, members=res))
    return path

def unpack(x, fam):
    import ngx1_core as C
    lo = 0.05 if fam == "S" else 0.5
    sk = lo + (1.0 - lo) / (1.0 + np.exp(-np.asarray(x[:13])))
    f = math.exp(math.log(0.5) + math.log(4.0) / (1.0 + math.exp(-min(max(x[13], -50.0), 50.0))))
    return sk, f

def pack(sk, f, fam):
    lo = 0.05 if fam == "S" else 0.5
    p = np.clip((np.asarray(sk) - lo) / (1.0 - lo), 1e-4, 1 - 1e-4)
    q = min(max((math.log(f) - math.log(0.5)) / math.log(4.0), 1e-4), 1 - 1e-4)
    return np.concatenate([np.log(p / (1 - p)), [math.log(q / (1 - q))]])

def starts(fam):
    import ngx1_core as C
    out = [pack(C.S_FORMB(), 1.0, fam), pack(np.linspace(0.5, 1.0, 13), 1.0, fam)]
    if fam == "S":
        dip = C.S_FORMB().copy(); dip[(C.KN >= -2.5) & (C.KN <= -1.5)] = 0.2
        out.append(pack(dip, 1.0, fam))
    else:
        out.append(pack(np.clip(C.S_FORMB() + 0.15, 0.5, 1.0), 0.7, fam))
    rng = np.random.default_rng(20261210 + (0 if fam == "S" else 1))
    while len(out) < 8:
        out.append(rng.normal(0, 1.5, 14))
    return out

def spline_job(args):
    fam, foot, obj, var = args
    import ngx1_core as C
    from scipy.optimize import minimize
    path = os.path.join(WORK, f"spline_{fam}_{foot}_{obj}_{var}.json")
    ck = json.load(open(path)) if os.path.exists(path) else dict(fam=fam, foot=foot, obj=obj, var=var, starts=[])
    if ck.get("done"): return path
    rows = SUB[obj]
    for si, x0 in enumerate(starts(fam)):
        if si < len(ck["starts"]): continue
        best = {"T": 1e99}; nfev = [0]; t0 = time.time()
        def fobj(x):
            nfev[0] += 1
            sk, f = unpack(x, fam)
            m = C.Member("spline", C.lnnu_spline(sk), f)
            try:
                g = C.grade(m, foot, var, rows=rows)
            except Exception:
                return 1e6
            if g["T"] < best["T"]:
                best.update(T=g["T"], x=list(map(float, x)), sk=list(map(float, sk)), f=f, g=slim(g),
                            lnC=m.lnnu.lnC, all_ok=g["all_ok"])
            if g["all_ok"] or STOP["flag"]:
                raise StopIteration
            return g["T"]
        try:
            minimize(fobj, x0, method="Powell", options=dict(maxfev=2000, xtol=1e-3, ftol=1e-4))
        except StopIteration:
            pass
        best["nfev"] = nfev[0]; best["sec"] = time.time() - t0
        if STOP["flag"]:
            C.jdump(path, ck); return None
        ck["starts"].append(best)
        C.jdump(path, ck)
        print(f"[{fam} {foot} {obj} {var}] start {si}: T {best['T']:.3f} ok {best.get('all_ok')} nfev {nfev[0]}", flush=True)
    ck["done"] = True
    C.jdump(path, ck)
    return path

def main():
    nw = int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 4
    jobs = []
    for fam in ("S", "S+"):
        for foot in ("canonical", "alt"):
            for var in VARS:
                jobs.append((fam, foot, "P", var))
            jobs.append((fam, foot, "R1-R4", "E0"))
            jobs.append((fam, foot, "noR1", "E0"))
    with Pool(nw) as P:
        g = [P.apply_async(grid_job, (foot,)) for foot in ("canonical", "alt")]
        r = P.map_async(spline_job, jobs, chunksize=1)
        for x in g: print("grid:", x.get(), flush=True)
        print("splines:", r.get(), flush=True)

if __name__ == "__main__":
    main()

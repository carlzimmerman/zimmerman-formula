#!/usr/bin/env python3
"""NGX1 D7 searches (post hoc, DEPARTURES D7): Set A {R1,R4,R5,R6,R7} (G1/G3 dropped), A' (Arm A band), and Set B
(form B's screen on every row: R4 fixed at the screened gamma, G1/G3 pass).  Same spline machinery as ngx1_search.py.
kappa = 1/2 and 5.41 FITTED.  Footings never pooled."""
import os, sys, json, time
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import ngx1_search as S

SETS = {"A": (("R1", "R4", "R5", "R6", "R7"), False, False), "Ap": (("R1", "R4", "R5", "R6", "R7"), True, False),
        "B": (("R1", "R4", "R5", "R6", "R7"), False, True)}

def job(args):
    fam, foot, st, var = args
    import ngx1_core as C
    from scipy.optimize import minimize
    rows, armA, scr = SETS[st]
    path = os.path.join(S.WORK, f"d7_{fam}_{foot}_{st}_{var}.json")
    ck = json.load(open(path)) if os.path.exists(path) else dict(fam=fam, foot=foot, set=st, var=var, starts=[])
    if ck.get("done"): return path
    for si, x0 in enumerate(S.starts(fam)):
        if si < len(ck["starts"]): continue
        best = {"T": 1e99}; n = [0]; t0 = time.time()
        def fobj(x):
            n[0] += 1
            sk, f = S.unpack(x, fam); m = C.Member("spline", C.lnnu_spline(sk), f)
            g = C.grade(m, foot, var, rows=rows, armA=armA, screenB=scr)
            if g["T"] < best["T"]:
                best.update(T=g["T"], sk=list(map(float, sk)), f=f, g=S.slim(g), lnC=m.lnnu.lnC, all_ok=g["all_ok"])
            if g["all_ok"]: raise StopIteration
            return g["T"]
        try:
            minimize(fobj, x0, method="Powell", options=dict(maxfev=2000, xtol=1e-3, ftol=1e-4))
        except StopIteration:
            pass
        best["nfev"] = n[0]; best["sec"] = time.time() - t0
        ck["starts"].append(best); C.jdump(path, ck)
        print(f"[D7 {fam} {foot} {st} {var}] start {si}: T {best['T']:.3f} ok {best.get('all_ok')} nfev {n[0]}", flush=True)
    ck["done"] = True; C.jdump(path, ck); return path

if __name__ == "__main__":
    jobs = [(fam, foot, st, var) for fam in ("S", "S+") for foot in ("canonical", "alt")
            for st, vs in (("A", ("E0", "E-A", "E-B")), ("Ap", ("E0",)), ("B", ("E0", "E-A", "E-B"))) for var in vs]
    with Pool(3) as P:
        print(P.map(job, jobs, chunksize=1), flush=True)

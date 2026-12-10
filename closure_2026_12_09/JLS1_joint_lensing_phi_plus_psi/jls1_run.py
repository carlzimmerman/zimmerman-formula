#!/usr/bin/env python3
"""JLS1 driver: G11a unit responses per (shape, footing) through the record's own harness (FROZEN_CRITERIA.md sections 2-4, 6).
Preemptible: one JSON per job in parts/ (git-ignored), resume skips done jobs, SIGTERM stops the pool and exits.
  nice -n 15 python3 -I -B jls1_run.py [--workers 6]
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing."""
import json, math, os, signal, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import jls1_core as C
PARTS = os.path.join(HERE, "parts"); os.makedirs(PARTS, exist_ok=True)


def shapes_e2():
    out = []
    for x1 in (0.05, 0.1, 0.2, 0.3, 0.5):
        for x2 in (0.3, 0.5, 0.75, 1.0, 1.5):
            if x2 <= x1: continue
            for q in (1.5, 2.0, 3.0): out.append(dict(key="T", x1=x1, x2=x2, xc=round(x2 * q, 4)))
    for x1 in (0.2, 0.5, 1.0):
        for x2 in (0.75, 1.0, 1.5, 2.0, 3.0):
            if x2 <= x1: continue
            for dc in (1.0, 2.0): out.append(dict(key="L", x1=x1, x2=x2, xc=x2 + dc))
    return out


RS = (0.03, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0)
def tag_e2(s): return f"e2{s['key']}_{s['x1']:g}_{s['x2']:g}_{s['xc']:g}"


def jobs():
    J = [("zero", dict(type="zero"))]
    J += [(f"d2_rs{rs:g}", dict(type="slip", eps=1.0, rs=rs)) for rs in RS]
    J += [(tag_e2(s), dict(type="redis", A=1.0, shape=s)) for s in shapes_e2()]
    J += [("lin_d2_rs0.5_x2", dict(type="slip", eps=2.0, rs=0.5)),
          ("lin_e2T_0.1_0.5_1.5_x2", dict(type="redis", A=2.0, shape=dict(key="T", x1=0.1, x2=0.5, xc=1.5))),
          ("K2_point1e11", dict(type="point", M=1e11)),
          ("K3_uniform", dict(type="uniform", rho=1e12))]          # Msun / Mpc^3
    return [(t, c, f) for t, c in J for f in C.FOOTS]


G = None
def work(job):
    tag, cand, f = job; fn = os.path.join(PARTS, f"G11_{tag}_{f}.json")
    if os.path.exists(fn): return tag, f, "skip"
    t0 = time.time(); v, b = C.g11_vec(G, f, cand)
    tmp = fn + ".tmp"; json.dump(dict(tag=tag, cand=cand, foot=f, v=v.tolist(), base=b.tolist(), sec=round(time.time() - t0, 1)), open(tmp, "w"))
    os.replace(tmp, fn); return tag, f, round(time.time() - t0, 1)


if __name__ == "__main__":
    nw = int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 6
    T0 = time.time(); print(f"JLS1 run: loading the G11a harness ...", flush=True)
    G = C.load_g11(); print(f"  harness loaded [{time.time() - T0:.0f} s]", flush=True)
    if C.LEAN:   # D1: the lean path must reproduce the full harness's stored vectors before any job runs
        for tag, cand, f in [j for j in jobs() if (j[0], j[2]) in (("zero", "canonical"), ("d2_rs0.1", "alt"))]:
            fn = os.path.join(PARTS, f"G11_{tag}_{f}.json")
            if not os.path.exists(fn): continue
            ref = json.load(open(fn)); v, b = C.g11_vec(G, f, cand)
            rel = float(np.max(np.abs(v - np.array(ref["v"])) / np.abs(np.array(ref["v"]))))
            print(f"  D1 check lean vs full harness [{tag} {f}]: max rel {rel:.1e}", flush=True)
            if rel > 1e-12: raise SystemExit("lean path differs from the full harness")
    todo = [j for j in jobs() if not os.path.exists(os.path.join(PARTS, f"G11_{j[0]}_{j[2]}.json"))]
    print(f"  jobs {len(jobs())}, to do {len(todo)}, workers {nw}", flush=True)
    import multiprocessing as mp
    ctx = mp.get_context("fork"); pool = ctx.Pool(nw)
    open(os.path.join(HERE, "parts", "pids.txt"), "w").write(" ".join(str(p.pid) for p in pool._pool) + f" {os.getpid()}\n")
    def stop(sig, frm):
        print(f"SIGTERM: stopping pool (done files kept) [{time.time() - T0:.0f} s]", flush=True); pool.terminate(); sys.exit(3)
    signal.signal(signal.SIGTERM, stop)
    n = 0
    for tag, f, s in pool.imap_unordered(work, todo):
        n += 1; print(f"  [{n}/{len(todo)}] {tag} {f} {s} s  [{time.time() - T0:.0f} s]", flush=True)
    pool.close(); pool.join(); print(f"JLS1 run done [{time.time() - T0:.0f} s]", flush=True)

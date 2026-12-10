#!/usr/bin/env python3
"""JLS1 G13a stage: unit responses per shape (both h), one JSON per shape in parts/ (resume skips done). Same candidates
as jls1_run.py. nice -n 15 python3 -I -B jls1_run13.py [--workers 4]. Adopts nothing."""
import json, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import jls1_core as C
import jls1_run as R
PARTS = os.path.join(HERE, "parts")


def jobs13():
    J = [(f"d2_rs{rs:g}", dict(type="slip", eps=1.0, rs=rs)) for rs in R.RS]
    J += [(R.tag_e2(s), dict(type="redis", A=1.0, shape=s)) for s in R.shapes_e2()]
    J += [("lin_d2_rs0.5_x2", dict(type="slip", eps=2.0, rs=0.5)),
          ("lin_e2T_0.1_0.5_1.5_x2", dict(type="redis", A=2.0, shape=dict(key="T", x1=0.1, x2=0.5, xc=1.5)))]
    return J


def work(job):
    tag, cand = job; fn = os.path.join(PARTS, f"G13_{tag}.json")
    if os.path.exists(fn): return tag, "skip"
    t0 = time.time(); co = C.g13_resp(cand)
    json.dump(dict(tag=tag, cand=cand, co=co, sec=round(time.time() - t0, 1)), open(fn + ".tmp", "w")); os.replace(fn + ".tmp", fn)
    return tag, round(time.time() - t0, 1)


if __name__ == "__main__":
    nw = int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 4
    T0 = time.time(); C.load_g13(); print(f"mc_g13a loaded [{time.time() - T0:.0f} s]", flush=True)
    todo = [j for j in jobs13() if not os.path.exists(os.path.join(PARTS, f"G13_{j[0]}.json"))]
    import multiprocessing as mp
    pool = mp.get_context("fork").Pool(nw)
    for n, (tag, s) in enumerate(pool.imap_unordered(work, todo), 1):
        print(f"  [{n}/{len(todo)}] {tag} {s} s [{time.time() - T0:.0f} s]", flush=True)
    pool.close(); pool.join(); print(f"G13a stage done [{time.time() - T0:.0f} s]", flush=True)

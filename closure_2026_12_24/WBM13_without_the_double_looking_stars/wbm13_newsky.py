#!/usr/bin/env python3
"""WBM13: made-up skies of the never-used wide pairs (WBM7's engine, its case `nohidden`: its own shapes and sizes, Gaia's errors times 1.08, no hidden stars), every pair kept in its place.
python3 -B wbm13_newsky.py NPROC NSKY     -> _external_data/wbm13/new_nohidden_{N,B_canonical,B_alt}.npy      no real speed is read"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); EXT = os.path.join(ROOT, "_external_data"); sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_24/WBM7_pairs_never_used"))
import wbm7 as Y


def job(x):
    k, g = x; at, v = Y.corners("nohidden", k); o = Y.made("N", 2000 + k, Y.X.alpha_of(Y.GL["N"]["c"]["sep_kAU"], v, at), g, f=0.0); return o["vt"].astype(np.float32), o["left"]


if __name__ == "__main__":
    t = time.time(); Y.setup(os.path.join(EXT, "wbm7"), ("N",)); Y.GL["J"] = json.load(open(Y.j("wbm7_shapes.json"))); n = int(sys.argv[2])
    for g in ("N", "B_canonical", "B_alt"):
        r = Y.run(job, [(k, g) for k in range(n)], int(sys.argv[1])); a = np.array([v for v, _ in r]); assert np.isfinite(a).all(); np.save(os.path.join(EXT, "wbm13", "new_nohidden_%s.npy" % g), a); print(g, a.shape, "most pairs that never passed", max(q for _, q in r), "middle %.4f" % np.median(a), "%.0f s" % (time.time() - t), flush=True)

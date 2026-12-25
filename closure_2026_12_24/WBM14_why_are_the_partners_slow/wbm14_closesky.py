#!/usr/bin/env python3
"""WBM14: made-up Newton skies of the never-used close pairs without hidden stars (WBM7's engine, as wbm13_newsky.py did for the wide ones). No real speed is read.
python3 -B wbm14_closesky.py NPROC NSKY   -> _external_data/wbm14/close_nohidden_N.npy"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); EXT = os.path.join(ROOT, "_external_data"); sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_24/WBM7_pairs_never_used"))
import wbm7 as Y


def job(k): at, v = Y.corners("nohidden", k); o = Y.made("cN", 3000 + k, Y.X.alpha_of(Y.GL["cN"]["c"]["sep_kAU"], v, at), f=0.0); return o["vt"].astype(np.float32), o["left"]


if __name__ == "__main__":
    t = time.time(); Y.setup(os.path.join(EXT, "wbm7"), ("cN",)); Y.GL["J"] = json.load(open(Y.j("wbm7_shapes.json"))); r = Y.run(job, list(range(int(sys.argv[2]))), int(sys.argv[1])); a = np.array([v for v, _ in r]); assert np.isfinite(a).all(); np.save(os.path.join(EXT, "wbm14/close_nohidden_N.npy"), a); print(a.shape, "most pairs that never passed", max(q for _, q in r), "middle %.4f" % np.median(a), "%.0f s" % (time.time() - t))

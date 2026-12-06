#!/usr/bin/env python3
"""SHR1 DEVELOPMENT ONLY (made before FROZEN_CRITERIA.md, on SHK1's own rungs dr >= 1.25e-4, whose numbers SHK1 had
already published): run the copied 1-D spherical scheme and store profiles r <= 1.6 every 5e-4 in work/ so the new
shock detectors can be shaped. Nothing read from these files is graded.
  python3 -I -B dev_profiles.py ROW CL DR
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import sys, os
sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from ka import ROWS, sph_solver

row, cl, dr = sys.argv[1], sys.argv[2], float(sys.argv[3])
kind, b, tb, Th, tend = ROWS[row]
s = sph_solver(kind, b, cl, dr)
m = s.rc <= 1.6
out_t = np.round(np.arange(5e-4, tend + 1e-12, 5e-4), 10)
out_t = np.unique(np.concatenate([out_t, [Th, tend]]))
Ps, vs = [], []
for T in out_t:
    s.advance_to(T)
    P, v, _ = s.prim()
    Ps.append(P[m, 0].astype(np.float32)); vs.append(v[m, 0].astype(np.float32))
np.savez_compressed(os.path.join(HERE, "work", f"dev_{row}_{cl}_{dr:g}.npz"), r=s.rc[m], t=out_t, Pi=np.array(Ps), v=np.array(vs))
print("done", row, cl, dr)

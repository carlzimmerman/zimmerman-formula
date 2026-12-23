"""OPR12 A1 blind, common parts. Pairs, weights and widths from MGP1's library in the tree with the corrected DESI masses (as WGH1 and KWH1 used it); orphans, skies, integrator, score are this program's own."""
import os, sys, math, json
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(os.path.dirname(HERE)); REPO = os.path.dirname(UP); EXT = os.path.join(REPO, "_external_data"); BIG = os.path.join(EXT, "opr12_blind"); os.makedirs(BIG, exist_ok=True)
os.environ["MGP1_SCRATCH"] = os.path.join(EXT, "ktp1", "sc"); sys.path.insert(0, os.path.join(EXT, "kwh1", "tree", "closure_2026_12_22", "MGP1_many_galaxy_pairs"))
import mgp1_lib as M
FT = ("canonical", "alt"); a_, h_ = .842842, .678; END = "Termination line: OPR12 A1 blind; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
class Out:
    def __init__(s, name): s.f = os.path.join(HERE, name); s.L = []
    def __call__(s, *x): t = " ".join(str(y) for y in x); print(t, flush=True); s.L.append(t)
    def close(s): s(END); open(s.f, "w").write("\n".join(s.L) + "\n")
RING = lambda R: np.digitize(R, M.RG[1:-1])

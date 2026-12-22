"""ENV2 main program, shared parts. Read only from other lanes: NWT32's library (distances, k(z), source cells), NWT30's rebuilt lens lists. Scratch files outside git.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, glob, json, time, ctypes, subprocess
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); W = os.environ.get("ENV2_SCRATCH", os.path.join(HERE, "cache"))
NW = os.path.join(REPO, "closure_2026_12_21", "NWT_new_ways_to_a_theory"); EXT = os.path.join(REPO, "_external_data"); LR = os.path.join(REPO, "real_research", "data", "lensing_rar")
sys.path.insert(0, os.path.join(NW, "NWT32_random_points")); import nwt32_lib as Q32
from nwt32_lib import chi_of, unit, shift, k_table, D2R
OM = .2793; H0 = 70.; CK = 299792.458; CHI = chi_of(OM); EZ = lambda z: np.sqrt(OM * (1 + z) ** 3 + 1 - OM)
DA = lambda z: CHI(z) / (1 + z)
DLUM = lambda z: CHI(z) * (1 + z)
EDGE = Q32.EDGE; RC = Q32.RC; NR = 15; LB = np.array([8.5, 10.3, 10.6, 10.8, 11.0]); NBIN = 4
RANGES = dict(inner=(.05, .4), middle=(.4, 1.1), outer=(1.1, 2.6)); RIX = {k: np.flatnonzero((RC > a) & (RC < b)) for k, (a, b) in RANGES.items()}
cb = lambda l: np.where((l >= LB[0]) & (l < LB[-1]), np.digitize(l, LB) - 1, -1)
class Out:
    def __init__(s, name): s.n, s.L, s.bad, s.t = name, [], [], time.time()
    def __call__(s, *a): t = " ".join(map(str, a)); print(t, flush=True); s.L.append(t)
    def check(s, n, ok, m=""):
        s(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
        if not ok: s.bad.append(n)
    def save(s, res=None):
        s(f"[{time.time() - s.t:.0f} s]"); open(os.path.join(HERE, s.n + ".out"), "w").write("\n".join(s.L) + "\n")
        if res is not None: json.dump(res, open(os.path.join(HERE, s.n + ".json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
def load(n): z = np.load(os.path.join(W, n + ".npz")); return {k: z[k] for k in z.files}

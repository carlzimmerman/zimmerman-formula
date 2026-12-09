#!/usr/bin/env python3
"""RAW11 stage merge: sums the worker parts of raw11_stage.py (--part i/n) into raw/raw11_stage_<label>.npz and runs
K-repro (lens rows of the KSY1-geometry variant against KSY1 / KLG1) and the counts. Prints no ESD.
  nice -n 17 python3 -I -B raw11_merge.py --label K1000|LEGACY --n 2
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import argparse, os, json, time
import numpy as np
ap = argparse.ArgumentParser(); ap.add_argument("--label", required=True); ap.add_argument("--n", type=int, required=True); a = ap.parse_args()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
D = os.path.join(REPO, "real_research", "data", "lensing_rar"); RAW = os.path.join(HERE, "raw")
T0 = time.time(); LOG = []
def say(s):
    s = f"[{time.time() - T0:7.1f} s] {s}"; print(s, flush=True); LOG.append(s)
parts = [np.load(os.path.join(RAW, f"raw11_stage_{a.label}_part{i}of{a.n}.npz")) for i in range(a.n)]
p0 = parts[0]; out = {k: p0[k] for k in p0.files}
for k in ("L", "Rn", "CON"): out[k] = sum(p[k] for p in parts)
for k in ("VARS", "lbin", "rbin", "patch", "rpatch", "R_edges"):
    assert all(np.array_equal(p[k], p0[k]) for p in parts), k
np.savez(os.path.join(RAW, f"raw11_stage_{a.label}.npz"), **out); say(f"merged {a.n} parts -> raw11_stage_{a.label}.npz")
RES = json.load(open(os.path.join(HERE, f"raw11_stage_{a.label}_part0of{a.n}.json"))); RES["parts"] = a.n
V = [str(x) for x in out["VARS"]]; VREP = V.index("A|0.2|pt|ksy1"); VC = V.index("A|0.2|pt|none"); NL = out["L"].shape[2]
ref = np.load(os.path.join(D, "ksy1_perlens_R.npz") if a.label == "K1000" else os.path.join(D, "klg1_kids_legacy", "klg1_perlens_LEGACY.npz"))
dmax = 0.0; zeq = True
for kk_, rk in ((0, "WGt"), (2, "WW"), (3, "NN")):
    mine = out["L"][VREP, kk_]; theirs = ref[rk]; nz = np.abs(theirs) > 0
    dmax = max(dmax, float(np.max(np.abs(mine[nz] / theirs[nz] - 1)))); zeq &= bool(np.array_equal(mine == 0, theirs == 0))
RES["checks"]["K-repro"] = dict(max_rel=dmax, zero_pattern_equal=zeq, ref=("ksy1_perlens_R.npz" if a.label == "K1000" else "klg1_perlens_LEGACY.npz"), pass_=bool(dmax <= 1e-6 and zeq))
say(f"K-repro lens rows (A, 0.2, point, KSY1 geometry) vs {RES['checks']['K-repro']['ref']}: max rel {dmax:.1e}, zero pattern equal {zeq} -> {'PASS' if RES['checks']['K-repro']['pass_'] else 'FAIL'}")
RES["counts"]["lenses_with_pairs"] = int((out["L"][VC, 2].sum(1) > 0).sum()); RES["counts"]["randoms_with_pairs"] = int((out["Rn"][VC, 2].sum(1) > 0).sum())
say(f"positions with pairs (A, 0.2, point, true geometry): lenses {RES['counts']['lenses_with_pairs']:,}, randoms {RES['counts']['randoms_with_pairs']:,}")
RES["merge_log"] = LOG
json.dump(RES, open(os.path.join(HERE, f"raw11_stage_{a.label}.json"), "w"), indent=1)
open(os.path.join(HERE, f"raw11_stage_{a.label}.out"), "w").write("\n".join(sum((open(os.path.join(HERE, f"raw11_stage_{a.label}_part{i}of{a.n}.out")).read().splitlines() for i in range(a.n)), []) + LOG) + "\n")

#!/usr/bin/env python3
"""RTN1 (FROZEN_CRITERIA.md, sha256 in FROZEN_SHA256.txt): the record's own law-off infall as C*'s supply.
FLD1's fld1_shells.py (fable52_push/FLD1_fold_reach) is executed from its own path with stated text insertions only
(CSD1's / XJ1's pattern; nothing on disk outside this folder changes):
  1. XJ1's per-shell passage counter n_hit and its series columns R_1, R_2, R_3 (CSD1's insertion text);
  2. CSD1's S-cos growing-mode patch delta_i = min(A M_b / M_X, 0.3) (CSD1's insertion text; A = 0 is FLD1's path);
  3. a read-only hook that keeps the shell state (r, v, dM, n_hit) at the first output with z <= 0.3 and at the end.
  nice -n 19 python3 -I -B rtn1_shells.py <footing> <logMb> <A> [N]  -> runs/rtn1_<footing>_M<logMb>_A<A>_N<N>.{json,npz}
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
SRC = os.path.join(REPO, "fable52_push", "FLD1_fold_reach", "fld1_shells.py"); code = open(SRC).read()
ft, lM, A = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]); N = int(sys.argv[4]) if len(sys.argv) > 4 else 1200

def ins(x, y):
    global code
    assert code.count(x) == 1, x
    code = code.replace(x, y)

ins("    crossed = np.zeros(N, bool)\n", "    crossed = np.zeros(N, bool)\n    nhit = np.zeros(N, int)\n")
ins("            rn[hit] = 2 * rw[hit] - rn[hit]; vh[hit] = np.abs(vh[hit])\n",
    "            rn[hit] = 2 * rw[hit] - rn[hit]; vh[hit] = np.abs(vh[hit]); nhit[hit] += 1\n")
ins("                       float(crossed.mean())])\n",
    "                       float(crossed.mean())] + [float(r[nhit >= k].max()) if (nhit >= k).any() else 0.0 for k in (1, 2, 3)]"
    " + RTN_HOOK(t, cos, r, v, dM, nhit, nbar(t), rf, rta))\n")
ins("        r = X / (1 + zi) * (1 + r_perturb); v = cos.H_of_a(1 / (1 + zi)) * r\n",
    "        r = X / (1 + zi) * (1 + r_perturb); v = cos.H_of_a(1 / (1 + zi)) * r\n"
    "        if CSD_A > 0:\n"
    "            _d = np.minimum(CSD_A * Mb / MX, 0.3); r = r * (1 - _d / 3); v = cos.H_of_a(1 / (1 + zi)) * r * (1 - _d / 3)\n")

NS = {"__file__": SRC, "__name__": "fld1_shells_rtn1"}
exec(compile(code, SRC, "exec"), NS)
SNAP = {}

def hook(t, cos, r, v, dM, nhit, nbar, rf, rta):
    z = 1 / cos.a_of_t(t) - 1
    st = dict(z=float(z), r=r.copy(), v=v.copy(), dM=np.asarray(dM).copy(), nhit=nhit.copy(), nbar=float(nbar), R_fold=rf, R_ta=rta)
    if "z0.3" not in SNAP and z <= 0.3: SNAP["z0.3"] = st
    SNAP["end"] = st
    return []

NS["RTN_HOOK"] = hook; NS["CSD_A"] = A
res = NS["run"](ft, lM, mode="hubble", law="off", N=N, grid="scaled")
name = f"rtn1_{ft}_M{lM:g}_A{A:g}_N{N}"
os.makedirs(os.path.join(HERE, "runs"), exist_ok=True)
arr = {}
for k, s in SNAP.items():
    for q in ("r", "v", "dM", "nhit"): arr[f"{k}_{q}"] = s[q]
np.savez_compressed(os.path.join(HERE, "runs", name + ".npz"), **arr)
out = dict(lane="RTN1", footing=ft, logMb=lM, A=A, N=N, law="off",
           series_cols=["t_since_start_gyr", "z", "R_fold_kpc", "R_ta_kpc", "fraction_crossed", "R_1_kpc", "R_2_kpc", "R_3_kpc"],
           series=res["series"], snap_meta={k: {q: s[q] for q in ("z", "nbar", "R_fold", "R_ta")} for k, s in SNAP.items()},
           charge_turned_around_over_Mb=res["charge_turned_around_over_Mb"], R_fold_end_kpc=res["R_fold_end_kpc"],
           R_ta_end_kpc=res["R_ta_end_kpc"], steps=res["steps"], wall_s=res["wall_s"],
           note="Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
json.dump(out, open(os.path.join(HERE, "runs", name + ".json"), "w"), default=float)
print(f"{name}: turned around {res['charge_turned_around_over_Mb']:.4f} M_b; R_fold {res['R_fold_end_kpc']:.1f} kpc; "
      f"R_ta {res['R_ta_end_kpc']:.1f} kpc; snaps {sorted(SNAP)} z {[round(SNAP[k]['z'], 4) for k in sorted(SNAP)]}; {res['wall_s']:.0f} s", flush=True)

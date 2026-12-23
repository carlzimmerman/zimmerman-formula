#!/usr/bin/env python3
"""FTC1B: own driver of the gate's lensing program (r32_grade.py, run read-only). Tabulates the model with ONLY the red, or ONLY the blue, lenses shifted.
  nice -n 10 python3 -B ftcb_lens.py ARM WORKDIR     ARM = B | law | L.   Writes ftcb_lens_ARM.json. Information only; kappa = 1/2, 5.41, L* FITTED."""
import os, sys, json, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(H))
arm, W = sys.argv[1], os.path.join(os.path.abspath(sys.argv[2]), "w_" + sys.argv[1]); os.makedirs(W, exist_ok=True); t0 = time.time()
R = os.path.join(REPO, "closure_2026_12_21/NWT_new_ways_to_a_theory/NWT32R_blind_review"); s = open(os.path.join(R, "r32_grade.py")).read(); s = s[:s.index('if __name__ == "__main__":')]
N = {"__file__": os.path.join(R, "r32_grade.py"), "__name__": "x"}; exec(compile(s, "r32", "exec"), N); N["C"] = W
l = os.path.join(W, "lists.npz")
if not os.path.exists(l): os.symlink(os.path.join(R, "cache", "lists.npz"), l)
G = N["harness"](N["lensfile"]("gate", 0)); N["remember"](G); fimf = dict(G["FIMF"])
if arm == "law": G["M3_formB"] = N["law"]
key = "L" if arm == "L" else "B"; F = ("canonical", "alt")
def model(foot): G["_cache"].clear(); return np.asarray(G["corner_set"](key, foot, 3, "R6cX")[0]["CENTRAL"]).tolist()
out = dict(R=np.asarray(G["RR"]).tolist(), d=np.asarray(G["dvec"]).tolist(), C=np.asarray(G["COV"]).tolist(), m={f: {} for f in F})
N["relens"](G, N["lensfile"]("gate", 0)); G["FIMF"].update(fimf)
for f in F: out["m"][f]["stored"] = model(f); print(arm, f, "stored", G["grade"](np.array(out["m"][f]["stored"]))["chi2"], flush=True)
base = N["lensfile"]("pub", 0.0); N["relens"](G, base); keep = G["NCNT"]; d = dict(np.load(base)); G["FIMF"].update(dict(central=0.0, top=0.0))
grid = [round(x, 2) for x in np.arange(-0.8, 1.01, 0.1)]
pts = [(0., 0.)] + [(x, 0.) for x in grid if x] + [(0., x) for x in grid if x] + [(0.3, 0.1), (0.5, -0.2)]
for a, b in pts:
    q = os.path.join(W, "s.npz"); np.savez(q, logM=d["logM"], typ=d["typ"], z=d["z"], Mgal=d["Mgal"] * 10 ** np.where(d["typ"] == 1, a, b)); N["relens"](G, q); G["NCNT"] = keep; G["FIMF"].update(dict(central=0.0, top=0.0))
    for f in F: out["m"][f][f"{a:.1f}:{b:.1f}"] = model(f)
    print(arm, a, b, round(time.time() - t0), [round(G["grade"](np.array(out["m"][f][f"{a:.1f}:{b:.1f}"]))["chi2"], 2) for f in F], flush=True)
json.dump(out, open(os.path.join(H, f"ftcb_lens_{arm}.json"), "w"))

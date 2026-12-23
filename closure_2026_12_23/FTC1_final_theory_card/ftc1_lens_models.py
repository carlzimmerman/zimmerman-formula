#!/usr/bin/env python3
"""FTC1, gate G11a: the light each theory predicts round the gate's lenses when the star masses of red or blue lenses are shifted from the published ones.
The gate's own grader (NWT32R's r32_grade.py on KRR1 through ISO1) is run read-only; only the lens masses change, neighbours stay as counted.
  nice -n 10 python3 -B ftc1_lens_models.py ARM FOOT WORKDIR SHIFTS      ARM B | law | L (ordinary halos), FOOT canonical | alt, SHIFTS "red:blue,red:blue,..." in dex (or "stored" for the gate's own masses)
Writes lens_ARM_FOOT_TAG.json. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import hashlib, json, os, sys, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(H, "..", "..")); arm, foot, S, sh = sys.argv[1], sys.argv[2], os.path.abspath(sys.argv[3]), sys.argv[4].split(",")
tag = hashlib.md5(sys.argv[4].encode()).hexdigest()[:6]; S = os.path.join(S, f"{arm}_{foot}_{tag}"); os.makedirs(S, exist_ok=True); t0 = time.time()
R32 = os.path.join(REPO, "closure_2026_12_21/NWT_new_ways_to_a_theory/NWT32R_blind_review"); src = open(os.path.join(R32, "r32_grade.py")).read().split('if __name__ == "__main__":')[0]
N = {"__file__": os.path.join(R32, "r32_grade.py"), "__name__": "r32"}; exec(compile(src, "r32_grade", "exec"), N); N["C"] = S
if not os.path.exists(os.path.join(S, "lists.npz")): os.symlink(os.path.join(R32, "cache", "lists.npz"), os.path.join(S, "lists.npz"))
G = N["harness"](N["lensfile"]("gate", 0)); N["remember"](G); fimf = dict(G["FIMF"]); m = "L" if arm == "L" else "B"
if arm == "law": G["M3_formB"] = N["law"]
base = N["lensfile"]("pub", 0.0); N["relens"](G, base); keep = G["NCNT"]; out = {}
for x in sh:
    if x == "stored": N["relens"](G, N["lensfile"]("gate", 0)); G["FIMF"].update(fimf)
    else:
        a, b = (float(y) for y in x.split(":")); d = np.load(base); q = os.path.join(S, "shifted.npz"); np.savez(q, logM=d["logM"], Mgal=d["Mgal"] * 10 ** np.where(d["typ"] == 1, a, b), typ=d["typ"], z=d["z"]); N["relens"](G, q); G["NCNT"] = keep; G["FIMF"].update(dict(central=0.0, top=0.0))
    G["_cache"].clear(); v = np.asarray(G["corner_set"](m, foot, 3, "R6cX")[0]["CENTRAL"]); out[x] = v.tolist(); print(arm, foot, x, "all 48: %.2f" % G["grade"](v)["chi2"], f"[{time.time() - t0:.0f} s]", flush=True)
json.dump(dict(arm=arm, foot=foot, m=out, R=G["RR"].tolist(), d=G["dvec"].tolist(), C=np.asarray(G["COV"]).tolist()), open(os.path.join(H, f"lens_{arm}_{foot}_{tag}.json"), "w"))

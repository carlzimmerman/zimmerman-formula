#!/usr/bin/env python3
"""ETM1 last step (only after the shift is measured): gate G11a's score with another early-type addition than +0.15 dex. NWT32R's r32_grade.py (form B, the law alone) and DOR1's dor1_lensfloor.py (road R24) are imported unchanged; only the number FIMF["central"] is replaced after the harness is built, and all files they write go to scratch.
    ETM1_TMP=... nice -n 10 python3 -B etm1_gate.py form|law|road ADD [per-bin early shifts, four numbers, comma list] [LATE]   -> $ETM1_TMP/gate/*.json
form, law: setting A (published cut and mass, stored neighbours: 284.7 / 274.0 and 187.2 / 137.8 at +0.15). road: DOR1's A_own (own neighbours: 73.0 / 70.1). Changes no gate word: fixing the gate is Carl's decision. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); NWT = os.path.join(REPO, "closure_2026_12_21", "NWT_new_ways_to_a_theory"); R32 = os.path.join(NWT, "NWT32R_blind_review"); TMP = os.environ["ETM1_TMP"]; arm, add = sys.argv[1], float(sys.argv[2]); BIN = [float(x) for x in sys.argv[3].split(",")] if len(sys.argv) > 3 and sys.argv[3] != "-" else None; LATE = float(sys.argv[4]) if len(sys.argv) > 4 else 0.0
tag = f"{arm}_{add:+.3f}" + ("_bins" if BIN else "") + (f"_late{LATE:+.3f}" if LATE else ""); W = os.path.join(TMP, "gate", tag); C = os.path.join(W, "r32c"); os.makedirs(C, exist_ok=True); os.makedirs(os.path.join(TMP, "gate"), exist_ok=True)
if not os.path.exists(os.path.join(C, "lists.npz")): os.symlink(os.path.join(R32, "cache", "lists.npz"), os.path.join(C, "lists.npz"))
sys.path.insert(0, R32); import r32_grade as Q
Q.C = C; build0, file0 = Q.harness, Q.lensfile
def build(path): NS = build0(path); NS["FIMF"]["central"] = add; return NS
def lensfile(kind, shift):
    p = file0(kind, shift)
    if kind == "gate" or not (BIN or LATE): return p
    d = np.load(p); ib = np.clip(np.digitize(d["logM"], Q.EDG) - 1, 0, 3); m = d["Mgal"] * np.where(d["typ"] == 1, 10 ** (np.array(BIN or [add] * 4)[ib] - add), 10 ** LATE); q = p.replace(".npz", "_mod.npz"); np.savez(q, logM=d["logM"], Mgal=m, typ=d["typ"], z=d["z"]); return q
Q.harness, Q.lensfile = build, lensfile
if arm in ("form", "law"):
    Q.run_all({"form": "form B", "law": "law alone"}[arm], ["pub+0.0"]); nm = {"form": "form B", "law": "law alone"}[arm]; g = json.load(open(os.path.join(C, f"g_pub+0.0_{nm[:3]}.json"))); r = {f: g["grades"][f"{nm}|{f}"]["CENTRAL"]["chi2"] for f in Q.FOOTS}; r["pull"] = g["pull"]
else:
    sys.path.insert(0, os.path.join(REPO, "closure_2026_12_22", "DOR1_wrongly_closed_doors")); import dor1_lensfloor as F; F.TMP = W; F.run("A_own"); j = json.load(open(os.path.join(W, "floor_A_own.json"))); r = {}
    for f in F.FEET: u = j[f]["puff"]; b = min((u[p]["1.0"]["rising"], float(p)) for p in u); r[f] = b[0]; r[f + "_puff"] = b[1]; r[f + "_law_own_neighbours"] = j[f]["share0"]; r[f + "_free"] = min(u[p]["1.0"]["free"] for p in u)
json.dump(dict(arm=arm, add=add, bins=BIN, late=LATE, chi2=r), open(os.path.join(TMP, "gate", tag + ".json"), "w"), indent=1); print(tag, r, flush=True)

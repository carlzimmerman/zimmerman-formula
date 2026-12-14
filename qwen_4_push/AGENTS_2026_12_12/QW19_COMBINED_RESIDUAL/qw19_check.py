#!/usr/bin/env python3
"""QW19 checker: re-derives every word from the printed numbers; refuses a physics list holding a nuisance feature.
  python3 -I -B qw19_check.py          -> CHECK OK / exit 1
  python3 -I -B qw19_check.py --t1     -> T1 twin (F2 added to the physics list), must exit 1
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import copy, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
NUIS = {"F1_logMb", "F2_Nspec", "F3_logNall", "F13_assigned_frac"}
def check(res, k2):
    e = []
    for f, o in res["footings"].items():
        if NUIS & set(o["physics"]): e.append(f"{f}: nuisance feature in the physics list {sorted(NUIS & set(o['physics']))}")
        if min(o["nA"], o["nB"]) < 1000:
            if o["word"] != "NO-DATA": e.append(f"{f}: should be NO-DATA")
            continue
        B = o["B"]; z, R2, st = B["z"], B["R2"], B["stable"]
        w = ("COMBINED-FOUND" if z >= 5 and R2 >= 0.03 and st else
             "COMBINED-WEAK" if (3 <= z < 5) or (z >= 5 and (R2 < 0.03 or not st)) else "COMBINED-NONE")
        if w != o["word"]: e.append(f"{f}: word {o['word']} but numbers give {w}")
        k = o["K1"]
        if k["pass_"] != (k["z_ge5"] == 0 and k["z_ge3"] <= 10): e.append(f"{f}: K1 flag inconsistent")
    if k2 is not None and k2["lane"] != "K2 PASS": e.append("K2 did not pass")
    return e
res = json.load(open(os.path.join(HERE, "qw19_results.json")))
if "--t1" in sys.argv:
    t = copy.deepcopy(res)
    for o in t["footings"].values(): o["physics"] = o["physics"] + ["F2_Nspec"]
    e = check(t, None); print("T1 twin:", "; ".join(e) if e else "NOT CAUGHT"); sys.exit(1 if e else 0)
e = check(res, json.load(open(os.path.join(HERE, "qw19_k2_injection.json"))))
print("CHECK OK" if not e else "CHECK FAILED: " + "; ".join(e)); sys.exit(1 if e else 0)

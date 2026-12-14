#!/usr/bin/env python3
"""QW21 checker: re-derives the part and lane words from the printed numbers.
  python3 -I -B qw21_check.py        -> CHECK OK / exit 1
  python3 -I -B qw21_check.py --t1   -> T1 twin (Part A word flipped), must exit 1
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import copy, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
def check(res, k2):
    e = []
    for f, o in res["footings"].items():
        if o["nA"] < 2000: wa = "NO-DATA"
        else:
            s, z = o["A"]["s"], o["A"]["z"]
            wa = "FINDER-CONFOUND" if z < 2 else ("SURVIVES-WINDOW" if z >= 5 and s > 0 else "WEAKENED")
        if wa != o["partA"]: e.append(f"{f}: Part A {o['partA']} but numbers give {wa}")
        s, z = o["B"]["s"], o["B"]["z"]
        wb = "HALO-CONTROL-SURVIVES" if z >= 5 and s > 0 else "HALO-CONTROL-ABSORBS" if abs(z) < 2 else "HALO-CONTROL-PARTIAL"
        if wb != o["partB"]: e.append(f"{f}: Part B {o['partB']} but numbers give {wb}")
        lane = ("CONFOUNDER-FOUND" if wa == "FINDER-CONFOUND" else
                "CONFOUNDER-CLEARED" if wa == "SURVIVES-WINDOW" and wb == "HALO-CONTROL-SURVIVES" else "OPEN")
        k = o.get("K1")
        if k and k["pass_"] != (k["z_ge5"] == 0 and k["z_ge3"] <= 10): e.append(f"{f}: K1 flag inconsistent")
        if k and not k["pass_"]: lane = "NO VERDICT (K1)"
        if lane != o["word"]: e.append(f"{f}: word {o['word']} but parts give {lane}")
    if k2 is not None and k2["lane"] != "K2 PASS": e.append("K2 did not pass")
    return e
res = json.load(open(os.path.join(HERE, "qw21_results.json")))
if "--t1" in sys.argv:
    t = copy.deepcopy(res)
    for o in t["footings"].values(): o["partA"] = "FINDER-CONFOUND"
    e = check(t, None); print("T1 twin:", "; ".join(e) if e else "NOT CAUGHT"); sys.exit(1 if e else 0)
e = check(res, json.load(open(os.path.join(HERE, "qw21_k2_twin.json"))))
print("CHECK OK" if not e else "CHECK FAILED: " + "; ".join(e)); sys.exit(1 if e else 0)

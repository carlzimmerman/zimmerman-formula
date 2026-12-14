#!/usr/bin/env python3
"""QW20 checker: re-derives the part and lane words from the printed numbers.
  python3 -I -B qw20_check.py        -> CHECK OK / exit 1
  python3 -I -B qw20_check.py --t1   -> T1 twin (part-1 word flipped), must exit 1
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import copy, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
def check(res, k2):
    e = []
    for f, o in res["footings"].items():
        if o["n_matched"] < 100: w1 = "NO-DATA"
        else:
            p = o["p1"]
            w1 = ("GAS-ABSORBS" if abs(p["z_gas"]) < 2 and p["z_diff"] >= 2 else
                  "GAS-DOES-NOT-ABSORB" if p["z_gas"] >= 3 else "GAS-UNDECIDED")
        if w1 != o["part1"]: e.append(f"{f}: part 1 {o['part1']} but numbers give {w1}")
        fs = o["p2"]["fstar"]
        w2 = ("ML-CANNOT" if fs == ">10" or fs > 2.5 else "ML-MARGINAL" if fs > 1.8 else "ML-CAN-ABSORB")
        if w2 != o["part2"]: e.append(f"{f}: part 2 {o['part2']} but f* gives {w2}")
        lane = ("SECOND-ARGUMENT-LEAD" if w1 == "GAS-DOES-NOT-ABSORB" and w2 == "ML-CANNOT" else
                "ACCOUNTING" if w1 == "GAS-ABSORBS" or w2 == "ML-CAN-ABSORB" else "OPEN")
        k = o.get("K1")
        if k and k["pass_"] != (k["gas_absorbs"] <= 10): e.append(f"{f}: K1 flag inconsistent")
        if k and not k["pass_"]: lane = "NO VERDICT (K1)"
        if lane != o["word"]: e.append(f"{f}: word {o['word']} but parts give {lane}")
    if k2 is not None and k2["lane"] != "K2 PASS": e.append("K2 did not pass")
    return e
res = json.load(open(os.path.join(HERE, "qw20_results.json")))
if "--t1" in sys.argv:
    t = copy.deepcopy(res)
    for o in t["footings"].values(): o["part1"] = "GAS-ABSORBS"
    e = check(t, None); print("T1 twin:", "; ".join(e) if e else "NOT CAUGHT"); sys.exit(1 if e else 0)
e = check(res, json.load(open(os.path.join(HERE, "qw20_k2_twin.json"))))
print("CHECK OK" if not e else "CHECK FAILED: " + "; ".join(e)); sys.exit(1 if e else 0)

#!/usr/bin/env python3
"""QW22 checker: re-derives each footing's word from its printed numbers.
  python3 -I -B qw22_check.py        -> CHECK OK / exit 1
  python3 -I -B qw22_check.py --t1   -> T1 twin (word flipped to MASS-LIKE), must exit 1
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import copy, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
def check(res):
    e = []
    for f, o in res["footings"].items():
        if o["n"] < 2000: w = "NO-DATA"
        else:
            si, so, seo, zd = o["s_in"], o["s_out"], o["se_out"], o["z_diff"]
            w = ("ANISOTROPY-LIKE" if so < 0.5 * si and zd >= 3 else
                 "MASS-LIKE" if so >= 0.5 * si and so / seo >= 5 and si > 0 else "UNDECIDED")
            if o.get("K1") and not o["K1"]["pass_"]: w = "NO VERDICT (K1)"
        if w != o["word"]: e.append(f"{f}: word {o['word']} but numbers give {w}")
    return e
res = json.load(open(os.path.join(HERE, "qw22_results.json")))
if "--t1" in sys.argv:
    t = copy.deepcopy(res)
    for o in t["footings"].values(): o["word"] = "MASS-LIKE"
    e = check(t); print("T1 twin:", "; ".join(e) if e else "NOT CAUGHT"); sys.exit(1 if e else 0)
e = check(res); print("CHECK OK" if not e else "CHECK FAILED: " + "; ".join(e)); sys.exit(1 if e else 0)

#!/usr/bin/env python3
"""TOR1, KB1 once more, over the start of the runs that are compared: tor1.py with orig against LBL1's finished runs, draw 1 (runs/) and draw 101 (pilot/): masses and states at 0 and 0.1 billion years.   python3 -B checks_b.py"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import tor1 as T
L = os.path.join(HERE, "..", "..", "_external_data", "lbl1")
for gal, orb, d, f in (("3e10", "round500", 101, "pilot/P_3e10_round500_10000_d101_orig.json"), ("1e11", "o1000_150", 101, "pilot/P_1e11_o1000_150_10000_d101_orig.json"), ("3e10", "o1000_150", 1, "runs/P_3e10_o1000_150_d1_orig.json")):
    z = json.load(open(f"{L}/{f}")); r = T.run("P", gal, orb, 10000, d, tmax=.1, say=False, rule="orig", grid=dict(lm=6, ns=256, nth=16)); same = [all(a[k] == b[k] for k in ("all", "stars", "G", "C", "X", "share", "rest", "held")) for a, b in zip(r["out"], z["out"])]
    print("PASS" if all(same) and len(same) == 2 else "FAIL", "KB1", gal, orb, "draw", d, "the same numbers at 0, 0.1 billion years:", same, flush=True)

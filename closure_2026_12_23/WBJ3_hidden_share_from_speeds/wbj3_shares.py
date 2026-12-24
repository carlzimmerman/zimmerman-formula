#!/usr/bin/env python3
"""WBJ3, afterwards (no vote): WBJ1's joint number at the shares this lane reads, U about 0.25 and R about 0.46, by straight lines through WBJ1's repaired skies at 0, 0.06, 0.179, 0.373.
  python3 -B wbj3_shares.py"""
import json, os, sys
import numpy as np
P = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "WBJ1_two_samples_ordinary_causes"); sys.path.insert(0, P); sys.dont_write_bytecode = True
from wbj1_grade import read
S = json.load(open(os.path.join(P, "wbj1_skies_A.json"))); D = json.load(open(os.path.join(P, "wbj1_data.json")))["fits"]; Q = json.load(open("wbj3.json")); SH = [(0, "f0"), (.06, "f06"), (.179, "f179"), (.373, "f373")]
for f in ("canonical", "alt"):
    def at(s, tag, x):
        a = [np.array(S["%s|%s|%s" % (s, n, tag)][f]["all"])[:, 0] for _, n in SH]; p = np.polyfit([q for q, _ in SH], [v.mean() for v in a], 1); return float(np.polyval(p, x)), float(np.mean([v.std(ddof=1) for v in a]))
    g = {s: D[s + "_cor"][f]["g"] for s in "UR"}; kap = {s: D[s + "_cor"][f]["kap"] for s in "UR"}
    for lab, x in (("published share", dict(U=.179, R=.179)), ("this lane's shares", {s: Q[f]["main"][s]["f"] for s in "UR"})):
        N = {s: at(s, "N", x[s]) for s in "UR"}; B = {s: at(s, "B_" + f, x[s]) for s in "UR"}; r = read(g, kap, N, B, f); print("%-9s %-18s U %.3f R %.3f: Newton's sky U %.3f R %.3f, z_N %+.2f z_B %+.2f  %s" % (f, lab, x["U"], x["R"], N["U"][0], N["R"][0], r["zN"], r["zB"], r["word"]))

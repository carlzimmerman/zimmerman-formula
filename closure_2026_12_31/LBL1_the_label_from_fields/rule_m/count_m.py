#!/usr/bin/env python3
"""LBL1, rule M: who turns the galaxy's bits into the cluster's? The first 1.2 billion years of the run 1e11 o1000_150, draw 1, with counters (same numbers, same run)."""
import os, sys, ctypes, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import lbl1m_count as L
s = L.Sim("P", "1e11", "o1000_150", 10000, 1, grid=dict(lm=6, ns=256, nth=16), rule="M"); c = slice(s.ns, None); o = (ctypes.c_long*8)()
ref = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs", "P_1e11_o1000_150_d1_M.json")))["out"]
for i in range(1, 13):
    s.go(25); s.L.rcn(o); n = np.bincount(s.st[c], minlength=4)[1:]; r = np.linalg.norm(s.x[c]-s.cen, axis=1); k = (s.st[c] == 2) & (r < 100); u = np.linalg.norm(s.v[c][k]-s.vc, axis=1)
    print(f"t {i/10:.1f} | G, C, broken {n} (the graded run: {[round(x*1e4) for x in ref[i]['share']]}) | so far: G to C by a touch inside the galaxy {o[0]}, C to G {o[1]}, G to C by the cluster's own charge {o[2]}, broken to C {o[3]} | C inside 100 kpc {k.sum()}, their speed against the galaxy, middle one {np.median(u) if len(u) else 0:.0f} km/s, galaxy against the cluster {np.linalg.norm(s.vc):.0f}, R {np.linalg.norm(s.cen):.0f}", flush=True)

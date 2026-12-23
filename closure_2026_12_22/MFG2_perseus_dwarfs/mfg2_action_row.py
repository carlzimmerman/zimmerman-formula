#!/usr/bin/env python3
"""MFG2, added after the opening, information only, no word: form B's own action as lane FRB1 reads it, a movable halo whose wake is stronger than H's: H with friction 1.7, 2.4 and 4 times as strong (own orbits, mfg2_orbits.py x1.7, x2.4, x4).
Printed: best -2 ln L minus L's and minus H's (positive: worse), start rule, median start of the light galaxies. python3 -B mfg2_action_row.py. Adopts nothing."""
import json, os
import numpy as np, mfg2_words as m
d = json.load(open(m.DATA)); y = np.array([np.log(d["R"][g["id"]][0] / g["Re"]) for g in m.S]); os.environ["ERR"] = "table"; err = m.errors(); F = m.Fit(y, err)
for foot in m.FT:
    b = {k: F.best(F.terms(m.forecast(*k.split("_")[:1], foot, k.split("_")[1]))) for k in ("L_base", "E_base", "S_base", "H_base", "H_x1.7", "H_x2.4", "H_x4")}
    for k, v in b.items(): assert k.endswith("base") or f"H_{foot}_{k[2:]}" in m.Z; print(f"{foot:10s}{k.replace('_base', '').replace('_', ' friction '):18s} against L {v[0] - b['L_base'][0]:+5.1f}, against H {v[0] - b['H_base'][0]:+5.1f}; start {np.exp(v[1][0]):.2f} R_e, powers {v[1][1]:+.2f} {v[1][2]:+.2f} {v[1][3]:+.2f}, scatter {m.TAU[v[2]]}, light galaxies start at {np.exp(np.median((v[1] @ F.X)[F.lt])):.2f} R_e")

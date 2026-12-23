#!/usr/bin/env python3
"""MFG2, added after the opening (post hoc): how much of the difference between two worlds is chance noise in the forecasts? The main fit is made with 112 orbits for each start and cluster mass, and with 448 (mfg2_orbits.py, variant "more",
336 further orbits with other random numbers for starts 0.6 to 4.5 and the masses that carry weight). The noise is measured as the spread of the differences of the two forecasts. Words as in mfg2_words.py. python3 -B mfg2_noise.py. Adopts nothing."""
import json, os
import numpy as np, mfg2_words as m
d = json.load(open(m.DATA)); y = np.array([np.log(d["R"][g["id"]][0] / g["Re"]) for g in m.S]); os.environ["ERR"] = "table"; err = m.errors()
for foot in m.FT:
    if f"L_{foot}_more" not in m.Z: continue
    q = slice(1, 7); print(f"== {foot} ==\nspread of ln radius between the forecasts with 112 and 448 orbits (starts 0.6 to 4.5):", {w: round(float(np.std((m.Z[f"{w}_{foot}_more"] - m.Z[f"{w}_{foot}_base"])[:, q])), 3) for w in m.W})
    for v, nm in (("base", "112 orbits (graded)"), ("more", "448 orbits (post hoc)")): o = m.words(y, err, foot, var=v, ns=300); print(f"{nm:22s}", m.show(o), "\n                      ", {k: round(x, 1) for k, x in o["all"].items()}, "| best start, powers, scatter:", {w: [round(float(z), 2) for z in (np.exp(b[1][0]), *b[1][1:], m.TAU[b[2]])] for w, b in zip(m.W, o["B"])}, flush=True)

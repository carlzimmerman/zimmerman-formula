#!/usr/bin/env python3
"""LBL1, no vote: test A once more with the fields at the place read with shapes up to l = 6, as fine as the program's own forces. Same snapshots (RULES.md's own runs, draw 1), same bits (within 100 kpc), same question.
The l = 2 column is made again here and must be the program's. python3 -B agree_l6.py"""
import glob, os, re, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import lbl1 as L
RUN = os.path.join(HERE, "..", "..", "_external_data", "lbl1", "runs"); tot = np.zeros(8); low = []
print("lowest of five snapshots: share of bits with RULES.md's answer, the galaxy's calm bits / all / broken")
for g in ("1e11", "3e10"):
    for o in ("alone", "o1000_150", "round500"):
        fs = [f"{RUN}/P_{g}_{o}_d1_orig_t{t}.npz" for t in range(1, 6)]
        if not all(map(os.path.exists, fs)): continue
        s = L.Sim("P", g, o, 10000, 1, grid=dict(lm=6, ns=256, nth=16), rule="place_t"); ns = s.ns; c = slice(ns, None); A, off = [], 0
        for f in fs:
            z = np.load(f); s.cen[:], s.vc[:] = z["cen"], z["vc"]; s.x[:] = z["x"]+z["cen"]; s.v[:] = z["v"]+z["vc"]; s.st[:] = z["st"]; s.spheres(); st = s.st[c]; held = s.held[c] > 0; i = np.linalg.norm(z["x"][ns:], axis=1) < 100
            h = {l: s.hold("LBL", s.local(l))[0] for l in (0, 2, 6)}; rows = [i & (st == 1), i, i & (st == 3)]; A.append([[(h[l] == held)[m].mean() if m.any() else 1. for m in rows] for l in (0, 2, 6)])
            old = z["l_holds"][2] > 0; off += int((old != h[2]).sum()); m = rows[0]; d = (h[6] != held) & m; tot += [m.sum(), (h[2] != held)[m].sum(), d.sum(), (d & h[6]).sum(), 0, 0, 0, 0]
        a = np.array(A).min(0); low.append(a) if o != "alone" else None
        print(f"  {g} {o:10s} | spheres {' '.join(f'{x:.3f}' for x in a[0])} | l = 2 {' '.join(f'{x:.3f}' for x in a[1])} | l = 6 {' '.join(f'{x:.3f}' for x in a[2])} | the program's own l = 2 answer differs from the one made here for {off} bits", flush=True)
a = np.array(low).min(0); print(f"lowest in the cluster: spheres {' '.join(f'{x:.3f}' for x in a[0])} | l = 2 {' '.join(f'{x:.3f}' for x in a[1])} | l = 6 {' '.join(f'{x:.3f}' for x in a[2])}\ncalm bits within 100 kpc in all snapshots {tot[0]:.0f}: differ at l = 2 {tot[1]/tot[0]:.4f}, at l = 6 {tot[2]/tot[0]:.4f}; of the last, held at the place only {tot[3]/max(tot[2], 1):.3f}")

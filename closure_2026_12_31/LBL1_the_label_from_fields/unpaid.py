#!/usr/bin/env python3
"""LBL1, on paper, after the burst was seen: what does it cost to read the heights on spheres? RULES.md lets a calm bit go, unpaid, where its height ON SPHERES is nil. What is the height of the action's field
AT THE PLACE of those bits at that moment? A bit that is let go from below nil without paying makes that much energy from nothing.
python3 -B unpaid.py   RULES.md's own runs (orig, draw 1) are taken up at their snapshots and go on for 0.1 billion years with RULES.md; nothing is changed, the height at the place is only read"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import lbl1 as L
R = os.path.join(HERE, "..", "..", "_external_data", "lbl1", "runs")
print("galaxy, orbit, from | let go by RULES.md in 0.1 billion years | of them below nil at the place by more than 1000 (km/s)^2 | height there, shapes to l = 2: 10, 50, 90 % | to l = 4: 10, 50, 90 % | made from nothing, mean a bit (l = 2)")
for gal, orb in (("3e10", "round500"), ("1e11", "o1000_150")):
    for t in (1, 2, 3, 4):
        f = f"{R}/P_{gal}_{orb}_d1_orig_t{t}.npz"
        if not os.path.exists(f): continue
        z = np.load(f); s = L.Sim("P", gal, orb, 10000, 1, grid=dict(lm=6, ns=256, nth=16), rule="orig"); c = slice(s.ns, None)
        s.cen[:], s.vc[:] = z["cen"], z["vc"]; s.x[:] = z["x"]+z["cen"]; s.v[:] = z["v"]+z["vc"]; s.st[:] = z["st"]; s.force(); H2, H4 = [], []
        for _ in range(25):
            s.L.steps(s.k, s.n, s.ns, *[L.P_(a) for a in (s.x, s.v, s.st, s.m, s.cen, s.vc, s.acc)], L.cd(s.dt), 0, *[None]*4, L.P_(s.h), L.P_(s.gd))
            s.spheres(); can = (s.st[c] == 1) & (s.held[c] == 0) & (s.sp["d1"][c] < L.D0/2) & (abs(s.sp["hg"][c]) < 1)
            if can.any(): h2, h4 = s.local(2)["H1"][can], s.local(4)["H1"][can]
            s.meet(); s.force()
            if can.any(): go = s.st[c][can] == 3; H2 += list(h2[go]); H4 += list(h4[go])
        H2, H4 = np.array(H2), np.array(H4); p = lambda a: np.percentile(a, [10, 50, 90]).round() if len(a) else "-"
        print(f"{gal} {orb} {t} | {len(H2):5d} | {np.mean(H2 < -1000) if len(H2) else 0:.2f} | {p(H2)} | {p(H4)} | {np.maximum(-H2, 0).mean() if len(H2) else 0:.0f}", flush=True)

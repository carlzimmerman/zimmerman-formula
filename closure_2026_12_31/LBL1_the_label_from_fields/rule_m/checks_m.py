#!/usr/bin/env python3
"""LBL1, rule M: checks of the program before any run (no mass is read). python3 -B checks_m.py"""
import os, sys, ctypes
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "..", "..", "..", "_external_data", "lbl1"); sys.path[:0] = [HERE, OUT]
import second_copy_for_timing as S, lbl1m as L
S.SO = os.path.join(OUT, "so"); g = dict(lm=6, nth=16)
a, b = S.Sim("P", "1e11", "o1000_150", 6000, 102, grid=g), L.Sim("P", "1e11", "o1000_150", 6000, 102, grid=g); a.go(25); b.go(25)
print("KM1 with orig the program gives the record bit for bit over 0.1 billion years:", abs(a.x-b.x).max() == 0 and abs(a.v-b.v).max() == 0 and (a.st == b.st).all())
# one round of touches among own bits only (no cluster): who touched, and did each pair obey the rule? pairs found by their kept mean velocity
for orb, rule in (("two50", "M"), ("one50", "M")):
    s = L.Sim("P", "1e11", orb, 10000, 102, grid=g, rule=rule); c = slice(s.ns, None); rng = np.random.default_rng(1); s.st[c][rng.random(s.N) < .2] = 3; st0, v0 = s.st[c].copy(), s.v[c].copy(); s.tm = 40.; s.spheres(); yg, yc, hg, hc = (s.sp[k][c].copy() for k in ("yg", "yc", "hg", "hc")); s.meet(); st1, v1 = s.st[c], s.v[c]
    ch = np.flatnonzero(np.abs(v1-v0).sum(1) > 1e-9); print(f"KM2 {orb}: bits that changed speed {len(ch)}, momentum moved {np.abs((v1-v0).sum(0)).max()/max(np.abs(v1-v0).sum(), 1e-9):.1e} of the sum of changes")
    left, bad, n = set(ch.tolist()), 0, [0, 0, 0]
    dv = v1-v0
    from scipy.spatial import cKDTree
    t = cKDTree(dv[ch]); d, j = t.query(-dv[ch], 1); ok = d < 1e-6
    for x, y in zip(ch[ok], ch[j[ok]]):
        if x > y: continue
        w0, w1 = np.linalg.norm(v0[x]-v0[y]), np.linalg.norm(v1[x]-v1[y]); A, B = st0[x], st0[y]; f = w1/w0
        if A == B and A < 3: n[0] += 1; bad += abs(f-.85) > 1e-6
        elif 3 in (A, B) and A != B: n[1] += 1; k = min(A, B); yk = .5*((yg if k == 1 else yc)[x]+(yg if k == 1 else yc)[y]); q = x if A == 3 else y; bad += not (w0 < 375 and w0**2 < 2*yk and abs(w1**2-(.7225*w0**2-4*max((hg if k == 1 else hc)[q], 0))) < 1e-3*w0**2)
        elif A != B: n[2] += 1; bad += not (w0**2 < (min(yg[x]+yg[y], yc[x]+yc[y])) and abs(f-.85) < 1e-6)
        else: bad += 1
    print(f"    pairs found {sum(n)}: same halo {n[0]}, broken with calm {n[1]}, two halos {n[2]}; pairs that break the rule: {bad}")
s = L.Sim("P", "3e10", "round500", 6000, 102, grid=g, rule="M"); s.go(25); c = slice(s.ns, None); r = np.linalg.norm(s.x[c]-s.cen, axis=1); s.spheres(); d1 = s.sp["d1"][c]; G1 = s.st[c] == 1
print("KM3 after 0.1 billion years in the cluster: states G, C, broken", np.bincount(s.st[c], minlength=4)[1:], "| let go so far", int(s.letgo[0]), "| G bits outside the outermost sphere with D1 >= D0/2 now (made since the last round):", int((G1 & (r > r[G1 & (d1 >= L.D0/2)].max())).sum()))
# the cluster's side: a thousand touches by hand
print("KM4 touches of a G bit with the cluster's charge in 0.1 billion years: met", s.cnt[2], "changed", s.cnt[3])
s = L.Sim("P", "3e10", "round500", 6000, 102, grid=g, rule="Mmut"); s.go(25); print("    the same with the sabotage: met", s.cnt[2], "changed", s.cnt[3], "states", np.bincount(s.st[c], minlength=4)[1:])

#!/usr/bin/env python3
"""LBL1: reads the logs of count_seeds.py. Which galaxy bits went over to the cluster, where, by whom, and did one that had gone over bring others along?
python3 -B read_seeds.py [NAME ...]   NAME as in _external_data/lbl1/seeds without .npz"""
import glob, os, sys
import numpy as np
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "_external_data", "lbl1", "seeds")
names = sys.argv[1:] or [os.path.basename(f)[:-4] for f in sorted(glob.glob(OUT+"/*.npz"))]
for name in names:
    z = np.load(f"{OUT}/{name}.npz"); q = z["events"]; t, k, a, p, r, u, rp, R, V = q.T; k, a, p = k.astype(int), a.astype(int), p.astype(int); n = len(z["st"])
    print(f"\n{name}: {n} bits, {len(q)} changes of state in 5 billion years")
    how = {}; gen = {}; go = []                                                    # how: what made a bit the cluster's last time; gen: length of the chain behind it
    for i in range(len(q)):
        if k[i] == 1:
            own = p[i] < 0; by = "the cluster's own charge" if own else how.get(p[i], "?"); g = 0 if own else gen.get(p[i], 0)+1
            go.append((t[i], r[i], u[i], own, by == "turned", g, R[i], V[i], rp[i])); how[a[i]] = "turned"; gen[a[i]] = g
        elif k[i] == 3: how[a[i]] = "settled"; gen[a[i]] = 0
        elif k[i] in (2, 4): how.pop(a[i], None); gen.pop(a[i], None)
    g = np.array(go, float).reshape(-1, 9)
    print(f"  galaxy's bits that went over to the cluster: {len(g)} = {len(g)/n:.4f} of all; by the cluster's own charge {int(g[:,3].sum())}, by a bit of this run that was the cluster's already {int((1-g[:,3]).sum())}: of these partners {int(g[:,4].sum())} had themselves gone over from the galaxy, {int((1-g[:,3]-g[:,4]).sum())} were broken bits that had settled in the cluster")
    print(f"  longest chain of bits that turned each other: {int(g[:,5].max()) if len(g) else 0}; where (distance from the galaxy's middle): inside 30 kpc {int((g[:,1]<30).sum())}, 30 to 100 {int(((g[:,1]>=30)&(g[:,1]<100)).sum())}, 100 to 300 {int(((g[:,1]>=100)&(g[:,1]<300)).sum())}, beyond {int((g[:,1]>=300).sum())}")
    for lo in np.arange(0, 5, .5):
        m = (g[:, 0] > lo) & (g[:, 0] <= lo+.5)
        if m.any(): print(f"    {lo:.1f} to {lo+.5:.1f}: {int(m.sum())} went over, at {np.percentile(g[m,1],[10,50,90]).round(0)} kpc from the middle, at {np.percentile(g[m,2],[10,50,90]).round(0)} km/s against it; the galaxy at {np.median(g[m,6]):.0f} kpc from the cluster's middle, moving at {np.median(g[m,7]):.0f} km/s")
    s = np.array([(t[i], r[i], R[i]) for i in range(len(q)) if k[i] == 3]).reshape(-1, 3)
    print(f"  broken bits that settled in the cluster {len(s)}: inside 30, 100 kpc of the galaxy's middle {int((s[:,1]<30).sum())}, {int((s[:,1]<100).sum())}; broken bits that settled in the galaxy {int((k==4).sum())}; the cluster's bits that came over to the galaxy {int((k==2).sum())}")
    b = q[k == 6]
    if len(b):                                                                     # letting go (rule 6), logged in the later form of the count
        print(f"  let go by rule 6: {len(b)}; galaxy's calm bits broken by a touch of 750 km/s or more: {int((k==5).sum())}, of them by the cluster's charge {int(((k==5)&(p<0)).sum())}")
        for lo in np.arange(0, 5, .1):
            m = (b[:, 0] > lo+1e-6) & (b[:, 0] <= lo+.1+1e-6); h = (k == 5) & (t > lo+1e-6) & (t <= lo+.1+1e-6)
            if m.sum() >= 30: print(f"    {lo:.1f} to {lo+.1:.1f}: let go {int(m.sum()):4d}, at {np.percentile(b[m,4],[10,50,90]).round(0)} kpc from the middle, at {np.percentile(b[m,5],[10,50,90]).round(0)} km/s against it; broken by touches {int(h.sum())}, settled again {int(((k==4)&(t>lo+1e-6)&(t<=lo+.1+1e-6)).sum())}; the galaxy at {np.median(b[m,7]):.0f} kpc, {np.median(b[m,8]):.0f} km/s")

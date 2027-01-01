#!/usr/bin/env python3
"""LBL1, on paper, after the burst was seen: does a tail that stays calm pull the halo out after it, and is its wall noise of few bits?
python3 -B tail_pull.py GAL ORB FILE T   FILE: a snapshot of _external_data/lbl1 (runs/... or runs_l6/... without _tT.npz)
1. The push and the wall act between all calm bits of one kind, far ones too. Their force on the calm bits near the middle is worked out twice: with the whole kind, and with the torn-off part (the kind's bits
   that RULES.md does not hold) made broken, which takes its push and its wall away. Gravity is left out in both. Told: the mean of the difference, along the line from the middle to the torn-off part.
2. The wall's depth W at the tail's bits, shapes up to l = 2, 4, 6, from all bits, from half of them, from a quarter (the weights made up for). Noise of few bits would grow as the bits get fewer."""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import lbl1 as L
gal, orb, f, t = sys.argv[1:5]; z = np.load(os.path.join(HERE, "..", "..", "_external_data", "lbl1", f"{f}_t{t}.npz"))
s = L.Sim("P", gal, orb, 10000, 1, grid=dict(lm=6, ns=256, nth=16), rule="place_t"); ns = s.ns; c = slice(ns, None)
s.cen[:], s.vc[:] = z["cen"], z["vc"]; s.x[:] = z["x"]+z["cen"]; s.v[:] = z["v"]+z["vc"]; s.st[:] = z["st"]; s.spheres()
x = s.x-s.cen; r = np.linalg.norm(x, axis=1); g = s.st == 1; held = s.held > 0; off = g & ~held
print(f"{f}, {t} billion years: calm bits of the galaxy {g.sum()}, of them not held by RULES.md (torn off) {off.sum()}, these at {np.percentile(r[off], [10, 50, 90]).round()} kpc; held {(g & held).sum()}")
a = np.zeros_like(s.x); b = np.zeros_like(s.x); st = s.st.copy(); P = L.P_
s.L.accel(s.n, P(s.x), P(st), P(s.m), P(s.cen), P(a), 2); st2 = st.copy(); st2[off] = 3; s.L.accel(s.n, P(s.x), P(st2), P(s.m), P(s.cen), P(b), 2); d = a-b
grav = np.zeros_like(s.x); s.L.accel(s.n, P(s.x), P(st), P(s.m), P(s.cen), P(grav), 1); R = np.linalg.norm(s.cen); tide = lambda X: (lambda q: -L.G*np.interp(np.log(np.linalg.norm(q, axis=1)), s.L.lR, s.L.tb[0])[:, None]*q/np.linalg.norm(q, axis=1)[:, None]**3)(X+s.cen)
t0 = tide(np.zeros((1, 3)))[0]
for lo, hi in ((0, 10), (10, 30), (30, 60), (60, 100)):
    k = g & held & (r >= lo) & (r < hi)
    if k.sum() < 20: continue
    e = x/r[:, None]; out = lambda q: np.einsum("ij,ij->i", q[k], e[k]); m = np.linalg.norm(d[k], axis=1)
    print(f"  held calm bits at {lo:3d} to {hi:3d} kpc: {k.sum():5d} | pull of the torn-off part's push and wall on them, size {np.median(m):7.0f}, outward {out(d).mean():+7.0f} | their own halo's push and wall, outward {out(b).mean():+7.0f} | the galaxy's gravity, outward {out(grav-tide(x)).mean():+7.0f} | the cluster's tide, size {np.median(np.linalg.norm(tide(x)[k]-t0, axis=1)):6.0f}   (km/s)^2/kpc")
rng = np.random.default_rng(3); keep = s.st[c].copy(), s.m[c].copy(); G = keep[0] == 1; o = off[c]
for l in (2, 4, 6):
    w = []
    for n in (1, 2, 4):
        u = rng.random(s.N) < 1/n; k = keep[0].copy(); k[G & ~u] = 3; s.st[c] = k; s.m[c] = keep[1]*n; w.append(np.median(s.local(l)["W1"][o])); s.st[c], s.m[c] = keep
    print(f"  l = {l}: middle value of the wall W at the torn-off bits: all bits {w[0]:7.0f}, a half {w[1]:7.0f}, a quarter {w[2]:7.0f} (km/s)^2")

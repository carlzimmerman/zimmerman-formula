#!/usr/bin/env python3
"""TOR1, part A, KA1 once more (added after it missed its line at s = 5 on the smaller galaxy, DEPARTURES.md): the sum on nested grids against one-dimensional integrals of the law SMOOTHED WITH THE SAME BALL.   python3 -B known_b.py"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import energy as N, tor1 as T
bad = 0
for gal, A, h in (("3e10", 128, 4), ("1e11", 224, 5.6)):
    x = T.galaxy(gal, 10000, np.random.default_rng(1)); m = x[2][-1]; x = x[0][8000:]; rng = np.random.default_rng(3)
    for s in (3, 5, 8, 12):
        q = N.law_smoothed(gal, s); g = N.Grid(A, h if s > 3 else A/round(A/3.5), 2*A, off=(.37, -.21, .13)); D = g.D(x, m, s); W = g.F(D)[1]; f = (.2, .4, .6, .8); pts = np.concatenate([(lambda u: u/np.linalg.norm(u, axis=1)[:, None]*a*q["edge"])(rng.normal(size=(200, 3))) for a in f]); H = g.slope(D, pts, s)[0].reshape(4, 200).mean(1); H1 = np.array([q["Hs"](a*q["edge"]) for a in f]); ok = abs(W/q["wall"]-1) < .02 and np.abs(H/H1-1).max() < .02; bad += not ok
        print(f"{'PASS' if ok else 'FAIL'} {gal} s {s}: wall part of F {W/q['wall']:.4f} of the smoothed integral; height at 0.2, 0.4, 0.6, 0.8 of the edge {H.round().astype(int)}, smoothed integral {H1.round().astype(int)}, ratio {np.round(H/H1, 4)}", flush=True)
print("ALL WITHIN 2 %" if not bad else f"{bad} MISS 2 %")

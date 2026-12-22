#!/usr/bin/env python3
"""BLW1: why every window is weak inside and strong outside a round body. Plummer sphere, 1e8 Msun, b 2 kpc (deep regime): the law's field against each window's, r/b 0.02 to 30.  --mutate not needed: no word depends on it"""
from blwlib import *
M, b = 1e8, 2.; c = Comp(1, 0, 0, lambda r: 3 * M / (4 * math.pi * b ** 3) * (1 + (r / b) ** 2) ** -2.5, 1e-3, 400.); rs = np.array([.02, .05, .1, .2, .5, 1, 2, 4, 8, 15, 30]) * b; print("r/b      " + " ".join(f"{r / b:7.2f}" for r in rs))
for s in W.SHAPES:
    F = Field([c], s, rs[0], .02, 6e4); g = []; T = []
    for r in rs: o = F.pull(r, 0., [[1.]]); gN = G * M * r / (r * r + b * b) ** 1.5; x = gN - o[0, 1, 0]; g.append(x / r); T.append(math.log10(x / (nu(gN / math.exp(F.a0[0])) * gN)))
    print(f"{s:8s} T " + " ".join(f"{t:+7.3f}" for t in T)); print("   g/r (centre = 1) " + " ".join(f"{x / g[0]:.3f}" for x in g)); F.close()
print("At the centre g/r tends to a constant for every window (the potential is a smooth average), while the law asks g ~ sqrt(r): T falls by half a dex per dex in r. Outside, T falls to 0 as the window forgets the body's size.")

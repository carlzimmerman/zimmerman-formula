#!/usr/bin/env python3
"""MFG2 second hand: the lead graded where the noise fits (Bc, spread of the skies x 0.8 and x 0.65): how often does a made-up sample from each world, at its own best start rule and at 1.6 R_e, give a D as far out as the real one? Information only."""
from compare2 import *
P3 = [("L", "S"), ("L", "H"), ("E", "S"), ("E", "H"), ("H", "S")]; n = 200
for foot in ("canonical", "alt"):
    for q in (80, 65):
        F = Fit(foot, full=1, cutoff=55, quiet=q); T = lambda y: np.array([F.like(v, y).sum(1).min() for v in range(4)]); real = T(F.y); rng = np.random.default_rng(5); D = lambda t, a, b: t[..., W.index(b)] - t[..., W.index(a)]
        print(f"== {foot}, spread x {q / 100}: real " + ", ".join("%s-%s %+.1f" % (a, b, D(real, a, b)) for a, b in P3))
        for w in range(4):
            for nm, ru in (("own best rule", F.G[F.like(w, F.y).sum(1).argmin()]), ("1.6 R_e", (np.log(1.6), 0, 0, 0.3, 0))):
                X = np.array([T(F.draw(w, ru, rng)) for _ in range(n)]); print("  truth %s, %-13s " % (W[w], nm) + " | ".join("%s-%s median %+.1f, 6 or more against the first %.2f, as far as real %.3f" % (a, b, np.median(D(X, a, b)), (D(X, a, b) <= -6).mean(), (D(X, a, b) <= D(real, a, b)).mean()) for a, b in P3), flush=True)

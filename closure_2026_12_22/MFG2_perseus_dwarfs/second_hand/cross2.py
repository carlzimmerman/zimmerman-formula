#!/usr/bin/env python3
"""MFG2 second hand: are the three readings fair? Made-up samples whose noise and selection come from made-up skies, graded with each reading.
  python3 cross2.py FOOT [n=60] [read=0]     readings: A published errors and the usual fitted radius (plan), B made-up skies' own spread and selection, C plain half-number radius and published errors
For each true world: median D, share with D <= -6 / >= +6, and share at least as far out as the real sample's D. Starts: the true world's own best rule in B, and 1.6 R_e with scatter 0.3. Information only."""
import sys
from compare2 import *
foot = sys.argv[1]; o = opts(sys.argv[2:]); n = o.pop("n", 60); rd = o.pop("read", 0); cu = o.pop("cutoff", 0); only = sys.argv[-1].split("=")[1] if sys.argv[-1].startswith("grade") else "BAC"; o.pop("grade", 0); tag = o.pop("var", "base"); F = {k: Fit(foot, var=tag, **q) for k, q in (("B", dict(full=1, read=rd, cutoff=cu)), ("A", dict(read=rd)), ("C", dict(plain=1))) if k in only}; T = lambda f, y: np.array([f.like(v, y).sum(1).min() for v in range(4)])
real = {k: T(f, f.y) for k, f in F.items()}; P3 = [("L", "S"), ("L", "H"), ("E", "S"), ("E", "H"), ("H", "S")]; rng = np.random.default_rng(11); D = lambda t, a, b: t[..., W.index(b)] - t[..., W.index(a)]
print(f"== {foot}, table {tag}, reading of arrived clusters {rd}, {n} samples each. Real D: " + " | ".join(k + " " + ", ".join("%s-%s %+.1f" % (a, b, D(real[k], a, b)) for a, b in P3) for k in F))
for w in range(4):
    for nm, ru in (("own best rule", F["B"].G[F["B"].like(w, F["B"].y).sum(1).argmin()]), ("1.6 R_e", (np.log(1.6), 0, 0, 0.3, 0))):
        Y = [F["B"].draw(w, ru, rng) for _ in range(n)]
        for k, f in F.items():
            X = np.array([T(f, y) for y in Y]); print("  truth %s, %-13s graded with %s: " % (W[w], nm, k) + " | ".join("%s-%s %+.1f (%.2f/%.2f; real %.2f)" % (a, b, np.median(D(X, a, b)), (D(X, a, b) <= -6).mean(), (D(X, a, b) >= 6).mean(), (D(X, a, b) <= D(real[k], a, b)).mean()) for a, b in P3) + " | scatter of y %.2f" % np.median([y.std() for y in Y]), flush=True)
print("  real scatter of y %.2f" % F["B"].y.std())

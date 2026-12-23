#!/usr/bin/env python3
"""MFG2 second hand: the real radii scatter less than any made-up sample. How do the words change if the copied fit is too noisy?   Rows: spread of the skies x 1, 0.8, 0.65, 0.5. Information only."""
from compare2 import *
for foot in ("canonical", "alt"):
    for k, o in (("B", dict(full=1)), ("Bc", dict(full=1, cutoff=55))):
        for q in (100, 80, 65, 50):
            r, F, A, kb = words(foot, dict(o, quiet=q), 100); rng = np.random.default_rng(1); sc = [np.median([F.draw(w, F.G[kb[w]], rng).std() for _ in range(60)]) for w in range(4)]
            print(foot, "%-2s spread x %.2f" % (k, q / 100), "| -2lnL", " ".join("%s %.1f (p %.2f, scatter %.2f)" % (x, r["tot"][x], r["p"][x], v) for x, v in zip(W, sc)), "|", " ".join("%s-%s %+.1f (%.2f)" % (a, b, r["D"][a + b], r["share"][a + b]) for a, b in PAIRS), "| starts of light", " ".join("%s %.1f" % (x, r["start"][x][0]) for x in W), "| real scatter %.2f" % F.y.std(), flush=True)

#!/usr/bin/env python3
"""WBM13, afterwards, no vote: do weak pairs, their partners and all strong pairs differ in shared redness (t, mag at MG 6)? A difference times the slope of wbm13_after.py is what metals could do to the gap.   python3 -B wbm13_after_t.py CUT"""
import sys
from wbm13_known import *
from wbm13_model import Model, stars, track, TG, EXT, HERE
cu = sys.argv[1]; P = props(); K = keep(cu); tr = track(); S = np.load(os.path.join(EXT, "wbm11/stars.npz")); q = Model(os.path.join(HERE, "wbm13_model_1.npz")); f = "canonical"
for z in ZA:
    o = stars(z, S, tr); k = np.flatnonzero(K[z]); t = q.post(o, k) @ TG; p = cut(P[z], K[z]); s = sets(p, z, f); w = s["w3"] / s["w3"].sum(); b = s["b"]; a = s["all"]
    print("%s %s shared redness, mean: weak %+.4f | partners %+.4f | all strong %+.4f ; weak minus partners %+.4f mag -> ln speed %+.4f at slope 0.41" % (z, cu, t[a].mean(), (t[b] * w).sum(), t[b].mean(), t[a].mean() - (t[b] * w).sum(), .41 * (t[a].mean() - (t[b] * w).sum())))

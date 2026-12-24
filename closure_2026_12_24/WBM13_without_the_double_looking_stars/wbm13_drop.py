#!/usr/bin/env python3
"""WBM13, afterwards, no vote: which matching property makes the partners of the weak pairs slow? Partners are the 3 most alike strong pairs (no limit on likeness) in all seven properties, in six (one dropped) and in one alone.
Number: ln of the partners' middle speed over the same pairs' Newton skies `main`, double-looking pairs out.   python3 -B wbm13_drop.py LIST CUT"""
import sys
from wbm13_known import *
z, cu = sys.argv[1:3]; f = "canonical"; P = props(); K = keep(cu); p = cut(P[z], K[z]); y = p["gN"] / A0[f]; wk, b = np.flatnonzero(y < 1), np.flatnonzero(y > 4); FW, FB = M5.feats(p, wk, z), M5.feats(p, b, z); v = np.log(real(z)[K[z]][b])[None]; m = np.log(np.maximum(sky("main", z, "N")[:, K[z]][:, b], 1e-4)); n = FW.shape[1]
NAMES = list(M5.SCALE); base = np.median(v) - np.median(m, 1).mean(); print("%s %s: %d weak, %d strong, %d properties; all strong pairs %+.3f" % (z, cu, len(wk), len(b), n, base))
for nm, c in [("all", list(range(n)))] + [("without " + NAMES[i], [j for j in range(n) if j != i]) for i in range(n)] + [("only " + NAMES[i], [i]) for i in range(n)]:
    r = np.random.default_rng(1); e = 1e-6 * r.normal(size=(len(b), len(c))); j = T10.cKDTree(FB[:, c] + e).query(FW[:, c], k=3)[1]; w = np.bincount(j.ravel(), minlength=len(b)).astype(float); a = wmid(m, w); d = wmid(m, w) - np.median(m, 1); print("   %-15s partners %+.3f +- %.3f   minus all strong %+.3f +- %.3f   (worth %.0f pairs)" % (nm, wmid(v, w)[0] - a.mean(), a.std(ddof=1), wmid(v, w)[0] - np.median(v) - d.mean(), d.std(ddof=1), w.sum() ** 2 / (w ** 2).sum()))

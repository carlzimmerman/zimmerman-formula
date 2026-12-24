#!/usr/bin/env python3
"""WBM11, the row "slower than 1.4 times circular" done right (departure 2): real AND made-up pairs above 1.4 get no weight; in wbm11.py only the real ones were left out, which pushes k^2 down.   python3 -B wbm11_slow_row.py"""
import sys
sys.argv = ["x"]
import wbm11 as Y
from wbm11 import *
class Slow(Y.Test):
    LIM = 1.4
    def w(self, s): return np.where(s < self.LIM, self.dl * self.g[np.digitize(s, GRID)], 0.)
S = np.load(os.path.join(OUT, "stars.npz")); sp = json.load(open(os.path.join(HERE, "wbm11_speeds_central.json"))); Y.Test = Slow
for lim in (1.4, 1.1):
    Slow.LIM = lim; q = {l: Y.directions(l, S, real_pool()) for l in ("N", "cN")}; m, e, c = put(q.values()); print("slower than %.1f times circular, real and made-up alike: k^2 = %.2f +- %.2f  %s" % (lim, m, e, a_word(m, e, sp["k2"], sp["err"])), {l: "%.2f +- %.2f" % (r["k2"], r["err"]) for l, r in q.items()}, flush=True)

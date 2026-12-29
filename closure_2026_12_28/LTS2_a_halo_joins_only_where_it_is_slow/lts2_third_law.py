"""LTS2, beside the page: does the program keep Newton's third law once a galaxy's halo stands beside its stars? The halo is moved off by hand and nothing else is changed; no cluster.
All forces here are the galaxy's own, so mass times acceleration, summed over everything, must vanish.   python3 -W ignore -B lts2_third_law.py"""
import sys, os; sys.dont_write_bytecode = True; ME = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(ME) + "/LTS1_the_last_two_sets_each_as_one"); os.environ.setdefault("NT", "2")
import numpy as np, lts1 as Q
out = []
def P(s): print(s, flush=True); out.append(s)
KM = 1.0
for gal in ("3e10", "1e11"):
    x, v, m, NS = Q.begin(gal, 80000); n = len(m); st = np.zeros(n, np.int64); st[NS:] = 1; c = x[:NS].mean(0); x = x - c; r = np.sqrt((x ** 2).sum(1)); near = np.flatnonzero((r < 10) & (np.arange(n) >= NS))
    P("%s, 80,000 charges. Halo moved by d kpc along one line. A: pull of the halo on the stars, per gram of star (km2/s2/kpc). B: the sum that must vanish, over the stars' part of it. C: pull back of the inner halo (within 10 kpc of its own middle) toward the stars" % gal)
    for d in (1., 2., 4., 8., 16., 25.):
        y = x.copy(); y[NS:, 0] += d; row = []
        for L in (4, 8):
            a = Q.Law(L=L).force(y, m, st); f = (m[:, None] * a)[:, 0]; row.append((f[:NS].sum() / m[:NS].sum(), f.sum() / abs(f[:NS].sum()), -(a[near, 0].mean() - f[:NS].sum() / m[:NS].sum())))
        P("  d %4.0f | %s" % (d, " | ".join("l to %2d: A %7.1f  B %+6.2f  C %8.1f" % (L, *q) for L, q in zip((4, 8), row))))
open(ME + "/lts2_third_law.out", "w").write("\n".join(out) + "\n")

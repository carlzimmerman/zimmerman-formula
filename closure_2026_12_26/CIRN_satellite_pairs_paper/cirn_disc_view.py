"""CIRN: two satellites on one infinitely thin turning disc, seen from a random side, and how often they go against each other at each angle from exactly opposite on the sky. Beside it the paper's second way of building discs: places on the sky held fixed, and only the axis turned, where the chance is 1 - a/180 (proved in lean/CIRN_Disc.lean, `turned_pair_degrees`). Pure geometry, no galaxy; made after the third reader's report.
python3 -B cirn_disc_view.py -> cirn_disc_view.out
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); g = np.random.default_rng(3); n = 8_000_000; o = []; tau = 2 * np.pi
off = lambda s, t: 180 - np.degrees(np.abs((s - t + np.pi) % tau - np.pi))
c = g.uniform(-1, 1, n); p, q = g.uniform(0, tau, (2, n)); a = off(np.arctan2(np.sin(p) * c, np.cos(p)), np.arctan2(np.sin(q) * c, np.cos(q))); ag = np.cos(p) * np.cos(q) < 0      # long axis of the disc as seen along x; the speed goes with x
s, t, w = g.uniform(0, tau, (3, n)); b = off(s, t); bg = np.cos(s - w) * np.cos(t - w) < 0
for lo, hi in ((0, 1), (0, 15), (15, 30), (30, 45), (45, 60), (60, 120), (120, 150), (150, 180)):
    k, m = (a >= lo) & (a < hi), (b >= lo) & (b < hi); o.append("%3d to %3d degrees from opposite: on one thin disc %.3f against each other (%.2f times the even number of pairs) | fixed places, axis turned %.3f, 1 - a/180 gives %.3f" % (lo, hi, ag[k].mean(), k.mean() * 180 / (hi - lo), bg[m].mean(), 1 - (lo + hi) / 360))
o.append("CIRN; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); print("\n".join(o)); open(os.path.join(H, "cirn_disc_view.out"), "w").write("\n".join(o) + "\n")

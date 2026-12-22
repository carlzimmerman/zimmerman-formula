#!/usr/bin/env python3
"""GAP1 by-product, control on gap1_blank_masses.py (suggested by lane SYN13's session): the same count of blank-mass neighbours in windows of equal depth far in front of and behind the lens, where they cannot be real neighbours.
Counts only, no shear; 12,000 random lenses. -> gap1_blank_control.out. Changes no word."""
import os, numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(HERE, "gap1_blank_masses.py")).read(); src = src[:src.index('def nearest')].replace("def P(s): print(s); OUT.append(s)", "def P(s): pass"); exec(compile(src, "bm", "exec"))
k = np.flatnonzero(blank); t = cKDTree(u(ra[k], de[k])); ck, mk = DC(z[k]), B[k]; s = np.random.default_rng(11).permutation(len(chi))[:12000]; Q = t.query_ball_point(X[s], 3.0 / chi[s], workers=4); lo = DC(np.array([.1, .5])); OUT = []
off = [(-10, 10)] + [(a, a + 10, -a - 10, -a) for a in (20, 50, 100, 150)]; H = np.zeros((len(off), len(s)), bool); use = np.ones((len(off), len(s)), bool)
for j, n in enumerate(Q):
    i = s[j]; n = np.asarray(n, int); d = ck[n] - chi[i] if len(n) else np.zeros(0); d = d[mk[n] > ln["logM"][i] - 1] if len(n) else d
    for a, w in enumerate(off): H[a, j] = np.any((d > w[0]) & (d < w[1])) or (len(w) == 4 and np.any((d > w[2]) & (d < w[3]))); use[a, j] = len(w) == 2 or (chi[i] + w[1] < lo[1] and chi[i] - w[1] > lo[0])
for a, w in enumerate(off):
    q = use[a]; line = f"{'within 10 Mpc (the rule)' if a == 0 else f'{w[0]} to {w[1]} Mpc in front or behind'}: {H[a, q].mean():.3f} +- {np.sqrt(H[a, q].mean() * (1 - H[a, q].mean()) / q.sum()):.3f} of {q.sum():,} lenses" + ("" if a == 0 else f"; the rule's own window on the same lenses {H[0, q].mean():.3f}"); print(line); OUT.append(line)
open(os.path.join(HERE, "gap1_blank_control.out"), "w").write("\n".join(OUT) + "\nCounts only. Changes no word.\n")

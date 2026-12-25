#!/usr/bin/env python3
"""WBM14 part A, before the reading: how often does each word come? Made-up Newton skies, 96, with T = -0.032 / -0.030 added to the strong pairs and nothing, half of it or all of it to the other pairs. Errors as in the reading: resampling was 1.1 to 1.2 times the skies' scatter on made-up speeds, 1.15 is used."""
from wbm14_words import *
O = {f: run(f, "p20", quiet=True) for f in FOOTS}
for f in FOOTS:
    for z in ZA: O[f][z]["err"] = {k: 1.15 * v for k, v in O[f][z]["sd"].items()}
from collections import Counter
for nm, a in (("nothing in the other pairs", 0), ("half of it", .5), ("all of it", 1)):
    c = Counter()
    for i in range(NS):
        Q = []
        for f, t in zip(FOOTS, (-.032, -.030)): v = joint(O[f], lambda z, k: O[f][z]["sky"][k][i] - O[f][z]["mean"][k] + t * (1 if k == "strong" else a)); e = [np.sqrt(joint_err(O[f], k, ZA)) for k in "TI"]; Q.append((v["T"], e[0], v["I"], e[1], np.hypot(*e)))
        c[wordA(Q)] += 1
    print("%-28s" % nm, dict(c), " errors T %.4f I %.4f (alt)" % tuple(e))

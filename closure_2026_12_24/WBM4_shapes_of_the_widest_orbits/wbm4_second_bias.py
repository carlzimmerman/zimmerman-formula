#!/usr/bin/env python3
"""Is the fit of wbm4_second.py shifted? 60 made-up lists of 6,000 pairs for each of four planted alphas, read with templates kept apart from the lists.
  python3 -B wbm4_second_bias.py     -> wbm4_second_bias.out (by redirect).  Information only; kappa = 1/2 FITTED."""
import re, os
import numpy as np
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "wbm4_second.py")).read(); exec(src[src.index("import os"):src.index("def fit(")].replace("__file__", repr(__file__)))
H = []
for al in AG:
    h = 0
    for _ in range(3): x, w = orbits(al, 400000, .1); h = h + np.histogram(x, EDGE, weights=w)[0]
    H.append(np.log(h / h.sum()))
H = np.array(H); g = np.linspace(AG[0], AG[-1], 3601)
for a0 in (.6, 1., 1.3, 1.5):
    x, w = orbits(a0, 3000000, .1); p = np.histogram(x, EDGE, weights=w)[0]; p /= p.sum(); b, e = [], []
    for _ in range(60):
        y = np.polyval(np.polyfit(AG, H @ rng.multinomial(6000, p), 5), g); k = y.argmax(); i = g[y > y[k] - .5]; b.append(g[k]); e.append((i[-1] - i[0]) / 2)
    print(f"planted {a0}: mean back {np.mean(b):.3f} +- {np.std(b) / 60 ** .5:.3f}, scatter {np.std(b):.3f}, error quoted {np.mean(e):.3f}", flush=True)

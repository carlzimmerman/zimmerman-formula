#!/usr/bin/env python3
"""WBJ3, looked at AFTER the reading (no vote): the far sample does not fit one mixture. What must differ between the two fastest-accelerated bins and the rest?
  python3 -B wbj3_after.py DIR"""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
from scipy.optimize import minimize
import wbj_mix as X
D0 = sys.argv[1]; OUT = {}


def fit2(mx, n, apart):
    """groups: weak = bins 0 to 5, strong = 6 and 7; the parameters named in `apart` are free in each. Order: A, then al, s, f, c."""
    na = ["al", "s", "f", "c"]; u = dict(al=1.0, s=.05, f=.1, c=.01); lim = dict(al=(0, 2.5), s=(.85, 1.2), f=(0, .9), c=(0, .15)); st = dict(al=1.4, s=1.01, f=.35, c=.001)
    key = [("A", 0)] + [(k, g) for k in na for g in ((0, 1) if k in apart else (0,))]; W = np.zeros((2, mx.nz, 1)); W[0, :-2] = 1; W[1, -2:] = 1

    def P(p):
        d = {k: v * u.get(k[0], 1.0) for k, v in zip(key, p)}; g = lambda k, i: d.get((k, i), d[(k, 0)])
        return sum(W[i] * mx.prob(d[("A", 0)], g("al", i), g("s", i), [g("f", i)], g("c", i)) for i in (0, 1))
    r = min((minimize(lambda p: X.nll(n, P(p)), [a0] + [st[k[0]] / u[k[0]] for k in key[1:]], method="L-BFGS-B", bounds=[(-1, 2)] + [(lim[k[0]][0] / u[k[0]], lim[k[0]][1] / u[k[0]]) for k in key[1:]], options=dict(maxiter=400, eps=1e-4, ftol=1e-11)) for a0 in (0.0, .7)), key=lambda r: r.fun)
    return {"%s%d" % k: round(float(v * u.get(k[0], 1.0)), 4) for k, v in zip(key, r.x)}, float(r.fun), X.deviance(n, P(r.x)), len(key)


for s in "RU":
    mx = X.Mix(os.path.join(D0, "draws_%s.npz" % s), "law"); D = np.load(os.path.join(D0, "real_%s.npz" % s)); n = mx.data(D["vt"], D["gN"], D["sk"]); print(s)
    for ap in ([], ["al"], ["f"], ["s"], ["al", "f"], ["al", "s"], ["al", "s", "f"]):
        d, L, dev, k = fit2(mx, n, ap); OUT["%s|%s" % (s, "+".join(ap) or "none")] = dict(d, nll=L, deviance=dev, k=k); print("  apart: %-8s deviance %.1f  parameters %d  %s" % ("+".join(ap) or "none", dev, k, d))
json.dump(OUT, open(os.path.join(X.HERE, "wbj3_after.json"), "w"), indent=1)

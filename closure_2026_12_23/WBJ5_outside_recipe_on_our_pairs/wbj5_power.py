#!/usr/bin/env python3
"""WBJ5, afterwards: what should the recipe read on skies that hold the law's boost, and what eats the rest?
  python3 -B wbj5_power.py DIR"""
import sys; sys.dont_write_bytecode = True
import os
import numpy as np
from wbj5 import X, FIVE, FOOTS, Fork


def job(a):
    s, foot, d = a; D = np.load(os.path.join(d, "draws_%s.npz" % s)); a0 = X.H.FOOT[foot]; y = D["g3"] / a0; ye = X.wbp.y_extN(a0); b = (1 + (X.W.FLOOR[foot] - 1) * ye / (ye + y)) ** 2; weak = y < 1
    o = dict(weak_share=float(weak.mean()), true_weak=float(b[weak].mean()), true_strong=float(b[~weak].mean())); B = np.load(os.path.join(d, "long_%s_B%s.npz" % (s, foot))); B = {k: B[k] for k in B.files}
    for name, kinds, kw in (("published kicks", ("published",), {}), ("published kicks, scale and e fixed", ("published",), dict(al=1.0, scale=1.0)), ("free kicks", FIVE, {}), ("free kicks, scale and e fixed", FIVE, dict(al=1.0, scale=1.0))):
        m = X.Mix(os.path.join(d, "draws_%s.npz" % s), "pull", foot, kinds); r = [X.fit(m, m.data(B["vt"][i], B["gN"][i], B["sk"][i]), **kw) for i in range(24)]; o[name] = (round(float(np.mean([q["x"] for q in r])), 3), round(float(np.std([q["x"] for q in r])), 3), round(float(np.mean([sum(q["shares"]) for q in r])), 3))
    return s, foot, o


if __name__ == "__main__":
    for s, f, o in Fork(4).map(job, [(s, f, sys.argv[1]) for f in FOOTS for s in "UR"]):
        print(f, s, "pairs below a0 %.3f; true pull there %.3f, above %.3f, ratio %.3f; G read (mean, scatter, kicked):" % (o["weak_share"], o["true_weak"], o["true_strong"], o["true_weak"] / o["true_strong"]), {k: v for k, v in o.items() if isinstance(v, tuple)})

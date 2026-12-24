#!/usr/bin/env python3
"""Did the fits of WBJ3, WBJ5 and WBJ6 find the best point? 24 random starts for each main fit, against the two starts the programs used.
  python3 -B wbj_starts.py DIR"""
import sys; sys.dont_write_bytecode = True
import os
import multiprocessing as mp
import numpy as np
import wbj_mix as X
D0 = sys.argv[1]; FIVE = ("0.1", "0.2", "0.4", "0.8", "1.6")


def job(a):
    s, mode, kinds, zones = a; mx = X.Mix(os.path.join(D0, "draws_%s.npz" % s), mode, "canonical", kinds, zones=zones); D = np.load(os.path.join(D0, "real_%s.npz" % s)); n = mx.data(D["vt"], D["gN"], D["sk"]); b = X.fit(mx, n); r = np.random.default_rng(5); K = len(kinds); best = b; L = []
    for _ in range(24):
        f = r.dirichlet(np.ones(K + 1))[:K] * r.uniform(.2, 1.0); st = dict(x=r.uniform(-.8, 1.8) if mode == "law" else r.uniform(.7, 1.5), al=r.uniform(.3, 2.3), s=r.uniform(.95, 1.1), c=r.uniform(0, .02), **{"f%d" % i: f[i] for i in range(K)}); q = X.fit(mx, n, start=st); L.append(q["nll"]); best = min(best, q, key=lambda z: z["nll"])
    return "%-3s %-6s kinds %d: program %.2f, best of 24 %.2f, median start %.2f | x %.3f -> %.3f, al %.2f -> %.2f, scale %.3f -> %.3f, kicked %.3f -> %.3f" % (s, mode, K, b["nll"], best["nll"], np.median(L), b["x"], best["x"], b["al"], best["al"], b["scale"], best["scale"], sum(b["shares"]), sum(best["shares"]))


if __name__ == "__main__":
    J = [("U", "law", ("published",), "g"), ("R", "law", ("published",), "g"), ("U", "pull", FIVE, "g"), ("R", "pull", FIVE, "g"), ("cU", "false", FIVE, "s"), ("cR", "false", FIVE, "s"), ("cU", "false", ("published",), "s"), ("cR", "false", ("published",), "s")]
    with mp.get_context("fork").Pool(5) as p:
        [print(x) for x in p.map(job, J, chunksize=1)]

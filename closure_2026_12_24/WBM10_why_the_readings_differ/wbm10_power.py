#!/usr/bin/env python3
"""WBM10, before the rules: how well each set of pairs could tell a kind of slow pair from chance. Only photometry and made-up skies are read.   python3 -B wbm10_power.py > wbm10_power.out"""
from wbm10_lib import *
D = Data(); T = {}
for f in FOOTS:
    for z in "UR":
        for pool in ("strong", "middle", "close"):
            S = D.sets(z, f, pool); V = {h: D.sky("main", S["list"], h) for h in ("N", "B_" + f)}; x = {h: np.array([[med(S, D.r(S["list"], v), k) for k in ("one", "all", "near", "raw")] for v in V[h]]) for h in V}
            q = {h: np.stack([x[h][:, 1] - x[h][:, 0], x[h][:, 2] - x[h][:, 1], x[h][:, 2] - x[h][:, 0], x[h][:, 3] - x[h][:, 0]], 1) for h in x}; T[f, z, pool] = q
            print(f"{f:9s} {z} {pool:6s} pairs {len(S['b']):5d} effective {S['eff']} partner found {S['found']:.2f} off {S['off']:.0e} ln pull {S['dpull']} ln sep {S['dsep']}")
            for h in q: print("      ", h[:1], "all-one, near-all, near-one, raw-one: mean", q[h].mean(0).round(4), "scatter", q[h].std(0, ddof=1).round(4), flush=True)

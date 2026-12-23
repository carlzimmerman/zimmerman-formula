#!/usr/bin/env python3
"""After section 6, information only, no word: which part of the made sky makes the gap between ALL and the list, and what one factor would close it. -> b3_where.out"""
from b3_sec5 import *
P = Out("b3_where"); z = np.load(os.path.join(W, "sums.npz")); T, w = z["T"].sum(0), z["w"].sum(0); S = Sky(); q = T / w[..., None, None]; e = S.e[1]
for n, r in RNG.items():
    v = 1 / e[:, r] ** 2; av = lambda x: (x[:, r] * v).sum() / v.sum(); g = {k: av(q[0, :, i] - q[1, :, i]) for k, i in (("hosts of satellites", 4), ("other halos", 3), ("outside halos", 5))}; o = av((q[0, :, :3] - q[1, :, :3]).sum(1)); sky = av(S.d[0] - S.d[1])
    P(f"{n} Mpc: gap in the sky {sky:.2f}; made: own {o:+.2f}, " + ", ".join(f"{k} {x:+.2f}" for k, x in g.items()) + f"; factor on the surroundings that this gap alone asks for {(sky - o) / sum(g.values()):.2f}")
    P("   by bin, sky / made (A = 0.637): " + "; ".join(f"{np.average((S.d[0]-S.d[1])[b, r], weights=v[b]):.2f} / {np.average((q[0,b,:3]-q[1,b,:3]).sum(0)[r] + .637*(q[0,b,3:6]-q[1,b,3:6]).sum(0)[r], weights=v[b]):.2f}" for b in range(4)))
P.save()

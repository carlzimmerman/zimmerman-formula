#!/usr/bin/env python3
"""Row of section 5, information only: 800,000 random points over the footprint taken off the measured ALL galaxies. -> b3_random.out. (They also cancel in section 6, where ALL and list carry the same.)"""
from b3_sec5 import *
P = Out("b3_random"); z = np.load(os.path.join(W, "sums.npz")); T, w = z["T"].sum(0), z["w"].sum(0); S = Sky(); Z = Sky("_rand"); e = S.e[0]; d = S.d[0] - Z.d[0]
for k, r in RNG.items(): v = 1 / Z.e[0][:, r] ** 2; P(f"{k} Mpc: random points {np.average(Z.d[0][:, r], weights=v):+.3f} +- {jse([np.average(x[0][:, r], weights=v) for x in Z.jk]):.3f} Msun/pc^2; ALL over made sky {amp(S.d[0], model(T, w)[0], e, r):.3f} -> {amp(d, model(T, w)[0], e, r):.3f}")
A = fitA(d, T, w, e); m = model(T, w, A)[0]; P(f"A {fitA(S.d[0], T, w, e):.3f} -> {A:.3f}, then " + " ".join(f"{amp(d, m, e, r):.3f}" for r in RNG.values())); P.save()

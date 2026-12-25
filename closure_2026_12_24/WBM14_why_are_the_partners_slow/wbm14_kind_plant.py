#!/usr/bin/env python3
"""WBM14 part A, test before the rules: a slowness that belongs to the kind of star, planted in all lists, must come back in the middle and close pairs as large as in the strong ones. Made-up skies only.   python3 -B wbm14_kind_plant.py FOOT CUT"""
from wbm14_teach import *
f, cu = sys.argv[1:3]; s = Teach(f, cu); V = features(s.P, s.F); m = spreads(V, s.P, f, cu); G = {l: design(V[l], m[l[-1]], np.arange(len(V[l]["MGb"]))) for l in V}; ix = {n: i for i, n in enumerate(NAMES)}; n = 24; O = {}; INFO = {z: pools(s.P, z, f, cu)[0] for z in ZA}; E = run(f, cu, quiet=True)
for z in ZA: E[z]["err"] = E[z]["sd"]
X = {l: np.log(np.maximum(sky14(l, "main", n), 1e-4)) for l in ZA + ZC}; M = {l: np.median(np.log(np.maximum(sky14(l), 1e-4)), 0) for l in X}
def C(add): return {z: contrast(INFO[z], {"w": (X[z] - M[z] + add[z])[:, kept(s.P[z], cu)], "c": (X["c" + z] - M["c" + z] + add["c" + z])[:, kept(s.P["c" + z], cu) & (s.P["c" + z]["th"] >= THMIN)]}) for z in ZA}
c0 = C({l: 0. for l in X}); KINDS = {"faint star's brightness": lambda q: q[:, ix["MGf"]], "error of motion": lambda q: q[:, ix["lnerr"]], "odd colours": lambda q: q[:, ix["xf2"]] + q[:, ix["xb2"]], "distance": lambda q: q[:, ix["dist"]], "distance times error": lambda q: q[:, ix["dist"]] * q[:, ix["lnerr"]], "disturbed stars": lambda q: q[:, ix["ruwe>1.1"]] + q[:, ix["over>.18"]]}
for nm, h in KINDS.items():
    a = .03; c = C({l: a * h(G[l]) for l in G}); v = joint(E, lambda z, k: float((c[z][k] - c0[z][k]).mean())); print(f, cu, "planted: %-24s strong %+.4f  middle %+.4f  close %+.4f  middle and close together %+.4f   ratio %.2f" % (nm, v["T"], v["middle"], v["close"], v["I"], v["I"] / v["T"]))

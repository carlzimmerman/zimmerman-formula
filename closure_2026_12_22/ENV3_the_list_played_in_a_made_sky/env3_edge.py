#!/usr/bin/env python3
"""ENV3, information only, written after section 5 was read (21:25) and before sections 6 and 7: how near the edge does the factor A of section 5 stand? The same section with other choices. Gives no word of the lane.
nice -n 10 python3 -B env3_edge.py -> env3_edge.out, .json. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from env3_stack import *
P = Out("env3_edge"); P(__doc__.split("\n")[0]); RES = {}; Q = measured(); y, e = prof(Q["all"]); c = 1 / e ** 2; dy = draws(Q["all"]); ix = np.r_[RIX["middle"], RIX["outer"]]
def one(t, how="lsq", **k):
    M = made(Q, **k); own = M["all", "own"][0] + M["all", "star"][0]; s = M["all", "sur"][0]
    f = (lambda d: float((c * (d - own) * s)[:, ix].sum() / (c * s ** 2)[:, ix].sum())) if how == "lsq" else (lambda d: float((c * (d - own))[:, ix].sum() / (c * s)[:, ix].sum())); A = f(y); dA = float(half(np.array([f(d) for d in dy]))); r1, r2 = ranges(y, c) / ranges(own + s, c), ranges(y, c) / ranges(own + A * s, c)
    w = "GOOD" if np.all(np.abs(r1[1:] - 1) <= .15) else "GOOD AFTER ONE NUMBER" if np.all(np.abs(r2[1:] - 1) <= .15) and .6 <= A <= 1.4 else "NOT GOOD ENOUGH"; RES[t] = dict(A=A, eA=dA, R=r1, R_A=r2, word=w); P(f"   {t:52s} A {A:.3f} +- {dA:.3f}; ratios without it {r1[1]:.3f}, {r1[2]:.3f}, with it {r2[1]:.3f}, {r2[2]:.3f}: {w}")
one("as frozen (section 5)"); one("A from the ratio of the means", "mean"); one("matter outside halos left out", light=1.); one("satellites not cut", uncut=True)
for cf in (.8, 1.2):
    if all(os.path.exists(os.path.join(W, f"sur_{a}_{cf}.npz")) and os.path.exists(os.path.join(W, f"own_{a}_{cf}.npz")) for a in range(3)): one(f"concentration {cf}", cf=cf)
P.save(RES)

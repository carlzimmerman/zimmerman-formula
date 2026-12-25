"""OPD1: reach of the fingerprint alone: the rule's column with crowding AND log of the pull itself held beside it, so only the way the effect grows in discs of weak own pull is left. Dealt-out misses; no real link read. -> opd1_reach2.out"""
from opd1_lib import *; Q = ready(); rng = np.random.default_rng(18)
for n in ("A20", "M21"):
    r = []
    for i in range(20): pl = i % 2; e = [dealt(q, rng) + pl * getattr(q, n) * q.S for q in Q]; r.append(Joint(Q, lambda q: [getattr(q, n), q.y, q.le], e=e).b[0])
    r = np.array(r); say(f"{n}, crowding and log pull held: planted 0 {r[::2].mean():+.3f} +- {r[::2].std():.3f}; planted 1 {r[1::2].mean():+.3f} +- {r[1::2].std():.3f}")
save("opd1_reach2.out")

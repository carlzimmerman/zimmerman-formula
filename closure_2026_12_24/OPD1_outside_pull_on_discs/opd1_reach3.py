"""OPD1: reach of the far pull (softened at 4 Mpc/h: near neighbours blurred out). Dealt-out misses; no real link read. -> opd1_reach3.out"""
from opd1_lib import *; Q = set_pull(ready(), soft_pull(4.)); rng = np.random.default_rng(28); c = lambda a: np.concatenate([getattr(q, a) for q in Q]); say("far pull over a0, tenths 1 5 9:", np.round(np.quantile(c("eA"), [.1, .5, .9]), 4), "; log with crowding y r %.2f, with speed x %.2f; spread %.2f" % (np.corrcoef(c("le"), c("y"))[0, 1], np.corrcoef(c("le"), c("x"))[0, 1], c("le").std()))
for n in ("A20", "M21"):
    r = []
    for i in range(20): pl = i % 2; e = [dealt(q, rng) + pl * getattr(q, n) * q.S for q in Q]; r.append([Joint(Q, lambda q: [getattr(q, n)], e=e).b[0], Joint(Q, lambda q: [getattr(q, n), q.y], e=e).b[0]])
    r = np.array(r); say(f"{n}: planted 0 alone {r[::2, 0].mean():+.3f} +- {r[::2, 0].std():.3f}, crowding held {r[::2, 1].mean():+.3f} +- {r[::2, 1].std():.3f}; planted 1 alone {r[1::2, 0].mean():+.3f} +- {r[1::2, 0].std():.3f}, held {r[1::2, 1].mean():+.3f} +- {r[1::2, 1].std():.3f}")
save("opd1_reach3.out")

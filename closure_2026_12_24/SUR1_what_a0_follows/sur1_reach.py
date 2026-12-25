"""SUR1: reach. Misses dealt out again among like discs, with each rule planted at its full size. No real link is read. -> sur1_reach.out"""
from sur1_lib import *; Q = fill(sets()); rng = np.random.default_rng(6); c = lambda a: np.concatenate([getattr(q, a) for q in Q]); say("discs", len(c("E")), "; tenths 1 / 5 / 9 of dm:", np.round(np.quantile(c("dm"), [.1, .5, .9]), 2), "; local expansion over mean:", np.round(10 ** np.quantile(c("E"), [.1, .5, .9]), 3), f"; at the floor {np.mean(10 ** c('E') < .301):.4f}; depth P (1000 km/s)^2:", np.round(np.quantile(c("P_"), [.1, .5, .9]), 2)); say("goes with crowding y: E %+.2f, T %+.2f, P %+.2f; E with P %+.2f; spreads E %.3f T %.3f P %.3f y %.3f" % (*[np.corrcoef(c(a), c("y"))[0, 1] for a in ("E", "T", "P_")], np.corrcoef(c("E"), c("P_"))[0, 1], *[c(a).std() for a in ("E", "T", "P_", "y")]))
for lab, a, full in (("E: a0 as the local expansion rate", "E", 1.), ("T: a0 as root of the local total density", "T", 1.), ("P: Hodson and Zhao 2017 eq. 19", "P_", .4343 / 2.25), ("P: Bekenstein, exp per (1000 km/s)^2", "P_", .4343)):
    o = []
    for pl in (0., full):
        r = []
        for _ in range(24): e = [dealt(q, rng) + pl * getattr(q, a) * q.S for q in Q]; r.append([Joint(Q, lambda q: [getattr(q, a)], e=e).b[0], Joint(Q, lambda q: [getattr(q, a), q.y], e=e).b[0]])
        r = np.array(r); o.append(f"planted {pl:.3f}: {r[:, 0].mean():+.4f} +- {r[:, 0].std():.4f}, crowding held {r[:, 1].mean():+.4f} +- {r[:, 1].std():.4f}")
    say(lab, " | ".join(o))
save("sur1_reach.out")

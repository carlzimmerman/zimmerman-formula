"""OPD1: reach. Misses dealt out again among like discs; published rules planted whole. No real link read. -> opd1_reach.out"""
from opd1_lib import *; Q = ready(); T = np.concatenate; rng = np.random.default_rng(8); c = lambda a: T([getattr(q, a) for q in Q])
for n in RULES: t = c(n + "t"); d = T([getattr(q, n) * q.S for q in Q]); say(f"{n}: change of log speed, tenths 1 5 9", np.round(np.quantile(t, [.1, .5, .9]), 4), "; part that goes with place, spread %.4f; with crowding y r %.2f, speed x %.2f, E %.2f" % (d.std(), np.corrcoef(d, c("y"))[0, 1], np.corrcoef(d, c("x"))[0, 1], np.corrcoef(d, c("E"))[0, 1]))
for n in list(RULES)[:3]:
    for pl in (0., 1.):
        r = []
        for _ in range(16): e = [dealt(q, rng) + pl * getattr(q, n) * q.S for q in Q]; r.append([Joint(Q, lambda q: [getattr(q, n)], e=e).b[0], Joint(Q, lambda q: [getattr(q, n), q.y], e=e).b[0], Joint(Q, lambda q: [getattr(q, n), q.y, getattr(q, n + "0")], e=e).b[0]])
        r = np.array(r); say(f"{n} planted {pl:.0f}: " + ", ".join(f"{l} {r[:, i].mean():+.3f} +- {r[:, i].std():.3f}" for i, l in enumerate(("alone", "crowding held", "rule's own middle freed too"))))
J = Joint(Q, lambda q: [q.M21, q.y], e=[dealt(q, rng) for q in Q]); say("cubes of 40 Mpc on dealt misses, M21 with crowding held: %.3f" % J.cubes(40.)[0]); save("opd1_reach.out")

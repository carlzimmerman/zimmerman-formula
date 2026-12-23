"""ALS1: reach, on misses dealt out again among like discs (same set, side of the sky, tenth of distance) and with the published amounts planted. No real link of misses with direction is read. -> als1_reach.out"""
from als1_lib import *; Q = sets(); u = np.concatenate([q.u for q in Q]); rng = np.random.default_rng(5); say("discs", len(u), "; mean direction", np.round(u.mean(0), 2), "; spread along each axis", np.round(u.std(0), 2))
three = lambda q: [q.y] + list(q.u.T)
F0 = np.array([solve(*table_(Q, three, [q.e[L.perm(q.g, rng)] for q in Q])[:2])[1:] for _ in range(150)]); say("free dipole, dealt out again: errors of the three parts (log10 a0)", np.round(F0.std(0), 4), "; length: middle %.4f, 95 per cent %.4f" % tuple(np.quantile(np.linalg.norm(F0, axis=1), [.5, .95])))
for k, (p, D) in CLAIM.items():
    c = u @ p; one = lambda q: [q.u @ p, q.y]; r = []
    for D_ in (0., D): r.append([solve(*table_(Q, one, [q.e[L.perm(q.g, rng)] + np.log10(1 + D_ * (q.u @ p)) * q.S / q.sp for q in Q])[:2])[0] for _ in range(100)])
    r = np.array(r) * np.log(10); say(f"{k}: cosine to it from {c.min():+.2f} to {c.max():+.2f}, tenths {np.quantile(c, .1):+.2f} / {np.quantile(c, .5):+.2f} / {np.quantile(c, .9):+.2f}; nothing planted D {r[0].mean():+.3f} +- {r[0].std():.3f}; claim planted D {r[1].mean():+.3f} +- {r[1].std():.3f}")
save("als1_reach.out")

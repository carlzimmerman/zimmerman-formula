"""FLW1: can the discs tell the rules apart? The misses are dealt out again among like discs (same set, same level), so every real link with the streams is gone; then a stream signal of rule p = 1 or p = 0.5 is planted. -> flw1_reach.out"""
from flw1_lib import *; S = discs(); attach(S, maps()); say("discs", {q.tag: len(q.e) for q in S}, "; middle of s:", [round(float(np.median(q.resp)), 3) for q in S], "; middle error of log speed:", [round(float(np.median(q.sp)), 3) for q in S]); say("spread of the log ratio, p = 1:", [round(float(q.r[1.].std()), 4) for q in S], "; p = 0.5:", [round(float(q.r[.5].std()), 4) for q in S], "; of their difference:", [round(float((q.r[1.] - q.r[.5]).std()), 4) for q in S])
rng = np.random.default_rng(9)
for lab, pl in (("nothing planted", None), ("p = 1 planted", 1.), ("p = 0.5 planted", .5), ("p = 0.75 planted", .75)):
    F_ = []
    for it in range(60): e = [q.e[L.perm(q.P.g, rng)] + (0 if pl is None else q.resp / q.sp * q.r[pl]) for q in S]; E, R, X = table_(S, e); F_.append(fits(normal(E, R)))
    b = np.array([f["b"] for f in F_]); pr = np.array([f["pair"] for f in F_]); p = np.array([f["p"] for f in F_]); dc = np.array([f["c2"][1] - f["c2"][3] for f in F_]); say(f"{lab:18s} b(p=1) {b[:, 3].mean():+.3f} +- {b[:, 3].std():.3f}; b(p=.5) {b[:, 1].mean():+.3f} +- {b[:, 1].std():.3f}; best p {np.mean(p):.2f} +- {np.std(p):.2f}; together p=1 {pr[:, 0].mean():+.2f} +- {pr[:, 0].std():.2f}, p=.5 {pr[:, 1].mean():+.2f} +- {pr[:, 1].std():.2f}; chi2(p=.5) less chi2(p=1) {dc.mean():+.1f} +- {dc.std():.1f}")
save("flw1_reach.out")

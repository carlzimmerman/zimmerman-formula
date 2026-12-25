"""SUR1: the reading by the frozen rules. python3 -B -W ignore sur1_read.py canonical|alt main|rows -> sur1_<part>_<footing>.out, .json"""
from sur1_lib import *; ft, part = sys.argv[1:3]; Q = fill(sets(ft)); O = {}; RULE = {"E": [("E", 1.)], "T": [("T", 1.)], "P_": [("P1", .434), ("P2", .193), ("P3", .217)]}; SYS = {"E": (np.hypot(.015, .046), np.hypot(.05, .046)), "T": (np.hypot(.03, .075), np.hypot(.10, .075)), "P_": (np.hypot(.002, .0018), np.hypot(.002, .0018)), "U": (.05, .09)}
def turn(rng):
    while True:
        q = rng.normal(size=4); q /= np.linalg.norm(q)
        if 2 * np.degrees(np.arccos(abs(q[0]))) > 30: break
    a, b, c, d = q; return np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)], [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)], [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]])
rng = np.random.default_rng(31); TR = [turn(rng) for _ in range(100)]
def setU(Q):
    for q in Q: q.U = .5 * np.log10(1 + q.dm)
    return Q
setU(Q)
def one(a, more=lambda q: [], use=None, Q=Q, full=False):
    f = lambda q: [getattr(q, a)] + more(q); J = Joint(Q, f, use); s = [J.cubes(40.)[0], J.cubes(80., seed=4)[0]]; b = J.b[0]; r = np.random.default_rng(9)
    s.append(np.std([Joint(Q, f, use, e=[dealt(q, r) for q in Q]).b[0] for _ in range(40 if full else 14)]))
    if full:
        t = []; keep = {q.tag: getattr(q, a) for q in Q}
        for R in TR:
            for q in Q: v = q.u @ R.T; setattr(q, a, depth(v, q.D) if a == "P_" else {"E": EOf, "T": TOf, "U": lambda m: .5 * np.log10(1 + m)}[a](dens(v, q.D)))
            t.append(Joint(Q, f, use).b[0])
        for q in Q: setattr(q, a, keep[q.tag])
        s.append(np.std(t))
    return b, s
def put(lab, a, b, s, held):
    e = np.hypot(max(s), SYS[a][held]); t = f"{lab:44s} {a.strip('_')} {b:+.4f} +- {max(s):.4f} ({' '.join(f'{x:.4f}' for x in s)}) total {e:.4f}"
    for n, v in RULE.get(a, []): k = (v - b) / e; t += f" | {n} {v}: {k:.1f} e below" + (" OUT" if k >= 5 else " fits" if abs(k) <= 2 and b >= 3 * e else " ?")
    say(t); O[f"{lab}|{a}"] = [float(b), float(max(s)), float(e)]
y_ = lambda q: [q.y]
if part == "main":
    say(ft)
    for a in ("E", "T", "P_", "U"):
        for lab, m, h in (("MAIN", lambda q: [], 0), ("* crowding held", y_, 1)): b, s = one(a, m, full=True); put(lab, a, b, s, h)
    c = lambda a: np.concatenate([getattr(q, a) for q in Q])
    for a in ("E", "P_"):
        ed = np.quantile(c(a), [0, .2, .4, .6, .8, 1]); ed[-1] += 1; f = lambda q: [((getattr(q, a) >= ed[i]) & (getattr(q, a) < ed[i + 1])) * 1. for i in range(1, 5)]; J = Joint(Q, f); s = np.maximum(J.cubes(40.), J.cubes(80.)); say(f"log a0 in fifths of {a.strip('_')}, lowest = 0; middles " + " / ".join(f"{np.median(c(a)[(c(a) >= ed[i]) & (c(a) < ed[i + 1])]):.2f}" for i in range(5)) + ":  " + "  ".join(f"{b:+.4f} +- {e:.4f}" for b, e in zip(J.b, s)))
else:
    F_, OLD = ("one", "edge", "cf4"), ("oldF", "oldA"); d9 = np.quantile(np.concatenate([q.dm for q in Q]), .9)
    for q in Q: q.lone = lone(q.P)
    V = ("E", "T", "P_", "U")
    for lab, kw in (("* old sets", dict(Q=[q for q in Q if q.tag in OLD])), ("* fresh sets", dict(Q=[q for q in Q if q.tag in F_])), ("nearer than 60 Mpc", dict(use=lambda q: q.D < 60)), ("* beyond 60 Mpc", dict(use=lambda q: q.D >= 60)), ("* lone discs", dict(use=lambda q: q.lone)), ("* densest tenth out", dict(use=lambda q: q.dm < d9)), ("* speed through the cosmos held", dict(more=lambda q: [q.x])), ("* three sky directions held", dict(more=lambda q: list(q.u.T)))):
        for a in V: b, s = one(a, **kw); put(lab, a, b, s, 0)
    for R in (8., 16.):
        fill(Q, R)
        for a in ("E", "T"): b, s = one(a); put(("* " if R == 8 else "") + f"map smoothed over {R:.0f} Mpc/h", a, b, s, 0)
    for lab, kw in (("* line shape and size out", dict(extra=("shape", "size"))), ("plain cz / 70", dict(mode="cz")), ("width W50", dict(how="W50"))):
        q2 = setU(fill(sets(ft, **kw)))
        for a in V: b, s = one(a, Q=q2); put(lab, a, b, s, 0)
save(f"sur1_{part}_{ft}.out"); json.dump(O, open(HERE + f"/sur1_{part}_{ft}.json", "w"), indent=1)

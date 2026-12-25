"""OPD1: the reading by the frozen rules. python3 -B -W ignore opd1_read.py canonical|alt <pull> <part> -> opd1_<pull>_<part>_<footing>.out, .json
pull = full (every neighbour, softened at 0.7 Mpc/h) or far (softened at 4 Mpc/h: near neighbours blurred out, only the large mass around is left); part = main, rows, more.
Strength A: 1 = the published rule at the size our own pull estimate gives it, 0 = no outside pull. Fits: alone; crowding y held; for the full pull also with log of the pull held (the fingerprint: only the way the effect grows in discs of weak own pull is left)."""
from opd1_lib import *; ft, PU, part = sys.argv[1:4]; SO = {"full": .7, "far": 4.}[PU]; TF = {"full": "turned", "far": "turnedfar"}[PU]; Q = set_pull(ready(ft), soft_pull(SO)); O = {}; T = np.concatenate; N3 = ("A20", "M21", "N21") if PU == "full" else ("M21",)
HOLD = {"alone": lambda q: [], "crowding held": lambda q: [q.y]}
if PU == "full": HOLD["fingerprint"] = lambda q: [q.y, q.le]
FAKE = dict(A20=.06, M21=.05, N21=.10)
def left(n, more, use=None, Q=Q): return abs(Joint(Q, lambda q: [getattr(q, n)] + more(q), use, e=[.027 * q.y * q.S + 1e-6 * np.random.default_rng(1).normal(size=len(q.e)) for q in Q]).b[0])   # what the supernovae still allow distances to do
def one(n, more, use=None, Q=Q, full=False):
    f = lambda q: [getattr(q, n)] + more(q); J = Joint(Q, f, use); s = [J.cubes(40.)[0], J.cubes(80., seed=4)[0]]; b = J.b[0]; r = np.random.default_rng(9); s.append(np.std([Joint(Q, f, use, e=[dealt(q, r) for q in Q]).b[0] for _ in range(40 if full else 12)]))
    if full:
        E = np.concatenate([np.load(PUB1 + f"/{TF}_{k}.npz")["e"] for k in (0, 1)]); cut = np.cumsum([0] + [len(q.e) for q in Q]); t = []; keep = [(getattr(q, n), q.le) for q in Q]
        for e in E:
            m = np.median(e)
            for q, a, b_ in zip(Q, cut[:-1], cut[1:]):
                v = e[a:b_].astype(float); q.le = np.log10(v / m)
                if n in RULES: r_, g = RULES[n]; setattr(q, n, (effect(r_, q.d.lms.values, q.d.lmhi.values, g(v)) - effect(r_, q.d.lms.values, q.d.lmhi.values, g(np.full(len(v), m)))) / q.S)
                else: setattr(q, n, q.le / q.S)
            t.append(Joint(Q, f, use).b[0])
        for q, (a, b_) in zip(Q, keep): setattr(q, n, a); q.le = b_
        s.append(np.std(t))
    return b, s
def put(lab, n, how, b, s, lf):
    e = np.sqrt(max(s) ** 2 + (lf ** 2 + FAKE[n] ** 2 if n in FAKE else lf ** 2)); O[f"{lab}|{n}|{how}"] = [float(b), float(max(s)), float(e)]; say(f"{lab:36s} {n:4s} {how:14s} {b:+.3f} +- {max(s):.3f} ({' '.join(f'{x:.3f}' for x in s)}) total {e:.3f}" + (f" | {b / e:+.1f} e from 0, {(.8 - b) / e:+.1f} e below 0.8" if n in FAKE else ""))
for q in Q: q.lone = lone(q.P)
if part == "main":
    say(ft, "discs", sum(len(q.e) for q in Q))
    for n in N3:
        for how, m in HOLD.items(): b, s = one(n, m, full=True); put("MAIN", n, how, b, s, left(n, m))
    for how in ("alone", "crowding held"): b, s = one("LP", HOLD[how], full=True); put("log speed per dex of pull", "LP", how, b, s, left("LP", HOLD[how]))
    c = T([q.le for q in Q]); ed = np.quantile(c, [0, .2, .4, .6, .8, 1]); ed[-1] += 1; zc = np.median(T([q.z for q in Q]))
    for lab, use in (("all", None), ("weak own pull", lambda q: q.z < zc), ("strong own pull", lambda q: q.z >= zc)):
        J = Joint(Q, lambda q: [((q.le >= ed[i]) & (q.le < ed[i + 1])) / q.S for i in range(1, 5)], use); s = np.maximum(J.cubes(40.), J.cubes(80.)); w = [np.mean(T([(q.M21 * q.S)[(q.le >= ed[i]) & (q.le < ed[i + 1]) & (np.ones(len(q.e), bool) if use is None else use(q))] for q in Q])) for i in range(5)]; say(f"log speed in fifths of the pull, weakest = 0, {lab}: " + "  ".join(f"{b:+.4f} +- {e:.4f}" for b, e in zip(J.b, s)) + "   the 2021 rule asks " + " ".join(f"{x - w[0]:+.4f}" for x in w[1:]))
elif part == "rows":
    F_, OLD = ("one", "edge", "cf4"), ("oldF", "oldA"); d9, p9, zc = np.quantile(T([q.dm for q in Q]), .9), np.quantile(T([q.eA for q in Q]), .9), np.median(T([q.z for q in Q]))
    for lab, kw in (("* old sets", dict(Q=[q for q in Q if q.tag in OLD])), ("* fresh sets", dict(Q=[q for q in Q if q.tag in F_])), ("nearer than 60 Mpc", dict(use=lambda q: q.D < 60)), ("* beyond 60 Mpc", dict(use=lambda q: q.D >= 60)), ("* lone discs", dict(use=lambda q: q.lone)), ("* densest tenth out", dict(use=lambda q: q.dm < d9)), ("* strongest pulls, a tenth, out", dict(use=lambda q: q.eA < p9)), ("weak own pull half", dict(use=lambda q: q.z < zc)), ("strong own pull half", dict(use=lambda q: q.z >= zc)), ("* speed through the cosmos held", dict(add=lambda q: [q.x]))):
        ad = kw.pop("add", lambda q: [])
        for n in [t for t in N3 if t != "N21"]:
            for how in ("alone", "crowding held"): m = lambda q, h=how: HOLD[h](q) + ad(q); b, s = one(n, m, **kw); put(lab, n, how, b, s, left(n, m, **kw))
else:
    def other(lab, Q2):
        for n in [t for t in N3 if t != "N21"]:
            for how in ("alone", "crowding held"): b, s = one(n, HOLD[how], Q=Q2); put(lab, n, how, b, s, left(n, HOLD[how], Q=Q2))
    if PU == "full": other("softened at 2 Mpc/h", set_pull(ready(ft), soft_pull(2.)))
    Q2 = set_pull(ready(ft), soft_pull(SO)); m = np.median(T([q.eA for q in Q2]))
    for q in Q2:
        for n in [t for t in N3 if t != "N21"]: f = RULES[n][1]; setattr(q, n, (c20(q.z, f(q.eA)) - c20(q.z, f(np.full(len(q.eA), m)))) / q.S)
    other("rule at half the hydrogen edge", Q2)
    for lab, kw in (("* line shape and size out", dict(extra=("shape", "size"))), ("plain cz / 70", dict(mode="cz")), ("width W50", dict(how="W50"))): q3 = ready(ft, **kw); other(lab, set_pull(q3, {q.tag: np.linalg.norm(pull(q.u, q.D, q.d.cz.values, SO), axis=1) for q in q3}, kw.get("how", "W20")))
save(f"opd1_{PU}_{part}_{ft}.out"); json.dump(O, open(HERE + f"/opd1_{PU}_{part}_{ft}.json", "w"), indent=1)

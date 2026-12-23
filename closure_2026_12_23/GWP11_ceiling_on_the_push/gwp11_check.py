"""GWP11 known answers (section 5).  python3 -W ignore -B gwp11_check.py N -> gwp11_check.out   |   MUTATE -> gwp11_MUTATE.out, exit 1: free charge still makes push
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from gwp11 import *; import gwp6_check as C6, gwp8_ladder as D; from scipy.optimize import linprog; from scipy.sparse import coo_matrix; LC, bad = [], 0
def ok(c, s): global bad; bad += not c; LC.append(("PASS " if c else "FAIL ") + s); print(LC[-1], flush=True)
def ball(sc=60., tau=2., T_=5., n=3000, Mc=1e11, M=1e10, R0=150., h=5., seed=7, cdt=.1, allpush=0.):
    """GWP6's lone ball (at rest, 150 kpc, no expansion) under a ceiling it passes. Motion, gravity, field energy on the nodes, cost of free charge and pools, every 0.1 Gyr"""
    take(); x = NEW[1]; HB = math.log(1 + h / 100); m = np.full(n, Mc / n); q = np.cumsum(m); R = R0 * ((q - .5 * m) / Mc) ** (1 / 3); s = Q.Run("canonical", M, R, m, lambda t: 1., lambda t: 1., y0=.08, v=np.zeros(n), streams=True, j=.35, tab=(0., 20. / Q.TU), cdt=cdt * fine(h) * STEP); s.p.Ec, s.p.sc, s.p.form = 1e30, sc, 1
    s.L2 = .02 * Q.G * (q + M) * s.R; s.met, s.gone = np.zeros(n), np.zeros(1); W7.put(x, QZ=0., HN=HB, ALLPUSH=allpush); W7.start(x, 1., seed); o = []; yc = 1.5 * sc * sc
    go = lambda a, b: x.slow(C.byref(s.p), a / Q.TU, b / Q.TU, s.R, s.v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, s.j, tau / Q.TU, .05, s.met, s.gone)
    for t in np.arange(0, T_ + 1e-9, .1):
        go(t, t + 1e-7); N = x.node_count(); S, A = arr(x.node_calm, N), arr(x.node_all, N); k = np.argsort(s.R, kind="stable"); r, v, l, q = s.R[k], s.v[k], s.L2[k], np.cumsum(s.m[k]); W = C6.field(.01 * np.exp(HB * np.arange(N)), np.maximum(np.cumsum(S), 1e-300), s.p.a0, s.D0, s.p.eps); b = W7.books(x)
        o.append([.5 * (s.m[k] * (v * v + l / (r * r))).sum() - (Q.G * s.m[k] * ((q - .5 * s.m[k]) / r + M / (r + s.p.ah))).sum() + W + yc * float((A - S).sum()) + b["pool"], W + yc * float((A - S).sum()), b["lost"], float(S.sum() / A.sum())])
        if t < T_ - 1e-9: go(t + 1e-7, t + .1)
    W7.put(x, ALLPUSH=0.); o = np.array(o); return dict(drift=float(np.abs(o[:, 0] - o[0, 0]).max() / (o[:, 1].max() + o[-1, 2])), calm=float(o[:, 3].min()), th=int((np.ctypeslib.as_array(x.th_now(), (n,)) > 0).sum()))
def cell(gx, gh, Q_, a0, D0, eps, energy=False):
    """push through every cell for the charge Q_ (one per cell), written again in numpy: slope of the field energy, or the energy itself"""
    D = Q.G * Q_[:, None] / (a0 * gx * gx); y0 = D0 / (1 - D0); E1 = (D - D0) / eps; b = 1 + eps - D; E2 = (-b + np.sqrt(b * b + 4 * eps * D)) / (2 * eps); E = np.where(D <= D0, 0., np.where(E1 <= y0, E1, E2)); w = np.array([5 / 9, 8 / 9, 5 / 9])
    if not energy: return a0 * gh * (E * w).sum(1)
    Lg = np.where(E <= y0, D0 * E, D0 * y0 + (E - np.log1p(E)) - (y0 - math.log1p(y0))) + eps * E * E / 2; return a0 * a0 / Q.G * gh * ((D * E - Lg) * gx * gx * w).sum(1)
def split(seed):
    """(b): a random body; the program's potential and calm charge against a cutting-plane minimiser of U + y_c x (free charge), which knows nothing of a border between calm and free"""
    z = np.random.default_rng(seed); take(); x = NEW[1]; f = FT[seed % 2]; h = 5.; HB = math.log(1.05); n = 3000; lg = np.concatenate([z.normal(z.uniform(.5, 3.3), z.uniform(.15, .8), n // 3) for _ in range(3)]); R = np.sort(np.clip(10 ** lg, .05, 2e4)); Mc = 10 ** z.uniform(10.5, 15.); m = Mc * z.dirichlet(np.ones(3)).repeat(n // 3) / (n // 3)
    m = m[z.permutation(n)]; sc = math.sqrt(10 ** z.uniform(-1.3, .3) * Q.G * Mc / (1.5 * np.median(R))); s = Q.Run(f, 1e10, R, m, lambda t: 1., lambda t: 1., y0=.08, v=np.zeros(n), streams=True, j=.35, tab=(0., 20. / Q.TU), cdt=.1); s.p.Ec, s.p.sc, s.p.form = 1e30, sc, 1; s.L2 = np.zeros(n) + 1e-9; s.met, s.gone = np.zeros(n), np.zeros(1); W7.put(x, QZ=0., HN=HB, ALLPUSH=0.); W7.start(x, 1., 1)
    x.slow(C.byref(s.p), 0., 1e-10, s.R, s.v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, s.j, 1e12, .05, s.met, s.gone); N = x.node_count(); A, S, y = arr(x.node_all, N), arr(x.node_calm, N), arr(x.node_y, N); yc = 1.5 * sc * sc; K = N - 1; r1 = .01 * np.exp(HB * np.arange(K)); gh = .5 * r1 * (math.exp(HB) - 1); gx = r1[:, None] + gh[:, None] * (1 + np.array([-1, 0, 1]) * .7745966692414834)
    F, dF = (lambda q: cell(gx, gh, q, s.p.a0, s.D0, s.p.eps, True)), (lambda q: cell(gx, gh, q, s.p.a0, s.D0, s.p.eps)); U0 = yc * Mc; I = np.arange(K); cut = [np.full(K, Mc * u) for u in np.concatenate([[0], np.geomspace(1e-6, 1, 60)])]
    rate = lambda q: (float(F(q).sum()) - yc * float(q[-1])) / U0; low = np.zeros(K); up_ = A[:K]; qb = np.cumsum(up_); best = rate(qb); dl, sg, rounds = Mc, U0, 0   # up to a constant: U + y_c (all - calm)
    from scipy.sparse import vstack
    for stage in range(7):                                                   # cutting planes; each stage measures charge and energy from the best point so far in smaller units, so that the solver's fixed tolerance shrinks with them
        for it in range(14):
            nc = len(cut); c = np.array(cut); g_, v_ = np.array([dF(q) for q in cut]), np.array([F(q) for q in cut]); a = (g_ * dl / sg).ravel(); b = ((F(qb) - v_ - g_ * (qb - c)) / sg).ravel(); rows, col = np.arange(nc * K), np.tile(I, nc); st = np.diff(np.append(0., qb))
            A1 = coo_matrix((np.concatenate([a, -np.ones(nc * K)]), (np.concatenate([rows, rows]), np.concatenate([col, col + K]))), shape=(nc * K, 2 * K)); A2 = coo_matrix((np.concatenate([np.ones(K), -np.ones(K - 1)]), (np.concatenate([I, I[1:]]), np.concatenate([I, I[:-1]]))), shape=(K, 2 * K)); w = np.concatenate([np.zeros(K), np.ones(K)]); w[K - 1] = -yc * dl / sg
            o = linprog(w, A_ub=vstack([A1, A2, -A2]).tocsr(), b_ub=np.concatenate([b, (up_ - st) / dl, st / dl]), bounds=[(-1, 1)] * K + [(None, None)] * K, method="highs"); rounds += 1
            if o.status != 0: break
            q = np.cumsum(np.clip(np.diff(np.append(0., qb + dl * o.x[:K])), 0, up_)); v = rate(q); lower = best + o.fun * sg / U0; new = [q] + [u * q + (1 - u) * qb for u in (.6, .25)]; far = float(np.abs(q - qb).max()); cut += new
            for p_ in new:
                v = rate(p_)
                if v < best: best, qb = v, p_
            gap = best - lower
            if gap < 1e-7 * sg / U0 * 30: break
        cut = [x_ for x_ in cut if np.abs(x_ - qb).max() < 1e3 * max(far, 1e-12 * Mc)][-60:] + [qb]; dl, sg = max(4 * far, 1e-10 * Mc), max(sg * 1e-2, 1e-13 * U0); cut += [np.clip(qb + dl * z_, 0, Mc) for z_ in (-1, -.3, -.1, .1, .3, 1)]
    e = np.append(np.cumsum(dF(qb)[::-1])[::-1], 0.); return dict(dy=float(np.abs(np.minimum(e, yc) - y).max() / yc), gap=float(gap), dE=rate(np.cumsum(S)[:K]) - best, free=float(1 - S.sum() / A.sum()), top=float(y[0] / yc), rounds=rounds)
BALL = {"ball": dict(tau=1e12), "ball, loss": dict(), "ball, loss, nodes 3": dict(h=3.), "twice": dict(tau=1e12, allpush=1.), "deep": dict(Mc=5e11, M=5e11, R0=100., sc=200., tau=1e12), "deep, loss": dict(Mc=5e11, M=5e11, R0=100., sc=200.)}
def known_(k):
    if k in BALL: return ball(**BALL[k])
    if k[0] == "split": return split(k[1])
    if k == "calm": return galaxy("alt", 1e10, 5, sc=1e7, vtf=300 / (math.sqrt(3) * 1e7))["d"]
    if k == "five": W4.NEW = W7.N5; L.CL, L.GA = W7.N5; W4.SC["OWN", "alt"] = 1e7; return W5.galaxy("alt", 1e10, 5, vtf=300 / (math.sqrt(3) * 1e7))["d"]
    if k[0] == "zero": o = cluster(k[1], "canonical", .4, yc=1e-6, tau=1e12); o.pop("books", None); return o
def books_(o, tx): ok(o["drift"] < .02, "%s: motion, gravity, field energy, cost of free charge and pools together stray by %.5f of the largest field energy plus what was handed over (0.02 allowed); least calm share %.2f, %d of 3000 shells thrown" % (tx, o["drift"], o["calm"], o["th"]))
if __name__ == "__main__":
    if sys.argv[1:] == ["MUTATE"]:
        books_(ball(**BALL["twice"]), "SABOTAGE, free charge still makes push"); s = "refused, exit 1" if bad else "NOT REFUSED"; print(s); open(HERE11 + "/gwp11_MUTATE.out", "w").write("\n".join(LC + [s, END]) + "\n"); sys.exit(1 if bad else 0)
    J = [k for k in BALL if k != "twice"] + ["calm", "five", ("zero", "xcop"), ("zero", "clash")] + [("split", i) for i in range(20)]
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: R = dict(zip(J, ex.map(known_, J)))
    e = float(np.abs(np.array(R["calm"]) - np.array(R["five"])).max()); ok(e < .02, "(a) ceiling out of reach, galaxy, alt, 1e10 Msun: against GWP5's program, largest difference %.4f dex (0.02 allowed)" % e)
    c, c0 = G1.word("canonical", lambda q, e: R["zero", q]), ctl("canonical"); e = max(abs(c[1][0] - c0[1][0]), abs(c[2][0] - c0[2][0])); ok(e < .3, "(a) ceiling at zero, no loss, clusters, canonical, history 0.4: C %+.2f | %+.2f, control without push %+.2f | %+.2f (0.3 allowed)" % (c[1][0], c[2][0], c0[1][0], c0[2][0]))
    V = [R["split", i] for i in range(20)]; e = max(v["dy"] for v in V); ok(e < 1e-4 and max(abs(v["dE"]) for v in V) < 1e-8, "(b) 20 random bodies, free share %.2f to %.2f (%d with some free charge): potential against the separate minimiser, largest difference %.1e of y_c (1e-4 allowed); energy above its least %.1e, its own gap %.1e" % (min(v["free"] for v in V), max(v["free"] for v in V), sum(v["free"] > 1e-9 for v in V), e, max(v["dE"] for v in V), max(v["gap"] for v in V)))
    for k, t in (("ball", "(c) a lone ball passes the ceiling, no loss"), ("ball, loss", "    with loss and exchange"), ("ball, loss, nodes 3", "    the same, nodes 3 per cent apart"), ("deep", "    a heavier ball, no loss"), ("deep, loss", "    the heavier ball, loss and exchange")): books_(R[k], t)
    lad = {r: D.Ladder(r) for r in "MS"}; LDRJ = json.load(open(ROOT + "/closure_2026_12_22/LDR1_weighed_ladder/ldr1.json"))
    for f in FT:
        for r, nm in (("M", "main"), ("S", "lone by star mass")): v = np.exp(lad[r].d["lN_" + f][0]) / np.array(LDRJ[nm][f]["N"]) - 1; u = np.exp(lad[r].d["lH_" + f][0]) / np.array(LDRJ[nm][f]["H"]) - 1; ok(max(abs(v)) < .01 and max(abs(u)) < .01, "ladder KA1 %s, row %s: LDR1's needs and held shares come back, worst %.4f and %.4f (0.01)" % (f, r, max(abs(v)), max(abs(u))))
        e = [lad[r].need(f, b, HB[f][b], RW, np.ones(len(RW))) / HB[f][b] - 1 for r in "MS" for b in range(6)]; ok(max(map(abs, e)) < .02, "ladder KA2 %s: the law with the held mass returns the held mass, worst %+.4f (0.02)" % (f, max(e, key=abs)))
    N = needs("canonical", lad["S"], False); q = [a / b for a, b in zip(N, NSIM["canonical"])]; n = sum(abs(math.log(x)) < math.log(1.35) for x in q); LC.append(("KA3 holds" if n >= 5 else "KA3 fails, the ladder says nothing") + ": canonical, no push at all needs %s, simulated halos %s, ratio %s: %d of 6 within 35 per cent (5 asked)" % (F2(N), F2(NSIM["canonical"]), F2(q), n)); print(LC[-1])
    LC.append("ALL PASS" if not bad else "%d FAILED" % bad); print(LC[-1]); open(HERE11 + "/gwp11_check.out", "w").write("\n".join(LC + [END]) + "\n"); sys.exit(1 if bad else 0)

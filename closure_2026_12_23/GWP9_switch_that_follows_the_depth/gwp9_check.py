"""GWP9 known answers (section 4).  python3 -W ignore -B gwp9_check.py N -> gwp9_check.out (picks the steepness)   |   MUTATE n -> gwp9_MUTATE.out, exit 1: calm charge N F in place of N dG/dy
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import time, json; from concurrent.futures import ProcessPoolExecutor
from gwp9_lib import *; import gwp6_check as C6; LG = []; bad = 0
def ok(c, s):
    global bad; bad += not c; s = ("PASS " if c else "FAIL ") + s; print(s, flush=True); LG.append(s); return c
def ball(p=4, lam=None, keep=1, wrong=0, sc=100., tau=2., T_=5., n=3000, Mc=1e11, M=1e10, h=5., seed=7, stp=6., cdt=.1, dt=.1, R0=150., L=.02):
    """GWP7's lone ball that crosses the band: motion, gravity, field energy on the nodes and pools"""
    HB = math.log(1 + h / 100); m = np.full(n, Mc / n); q = np.cumsum(m); R = R0 * ((q - .5 * m) / Mc) ** (1 / 3); s = Q.Run("canonical", M, R, m, lambda t: 1., lambda t: 1., y0=.08, v=np.zeros(n), streams=True, j=.35, tab=(0., 20. / Q.TU), cdt=cdt * fine(h)); s.p.Ec, s.p.sc, s.p.form = 1e30, sc, 1
    rule(p, lam, keep, wrong); x = NEW[1]; s.L2 = L * Q.G * (q + M) * s.R; s.met, s.gone = np.zeros(n), np.zeros(1); put(x, QZ=0., BAND=1., STP=stp / fine(h), HN=HB); W5.start(x, 1., seed, 1.); o = []; go = lambda a, b: x.slow(C.byref(s.p), a / Q.TU, b / Q.TU, s.R, s.v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, s.j, tau / Q.TU if tau < 1e8 else 1e9, .05, s.met, s.gone)
    for t in np.arange(0, T_ + 1e-9, dt):
        go(t, t + 1e-7); N = x.node_count(); S, y, F, nn, qq = (arr(x, k, N) for k in ("node_calm", "node_y", "node_f", "node_n", "node_q")); k = np.argsort(s.R, kind="stable"); r, v, l, q = s.R[k], s.v[k], s.L2[k], np.cumsum(s.m[k])
        K = .5 * (s.m[k] * (v * v + l / (r * r))).sum(); U = -(Q.G * s.m[k] * ((q - .5 * s.m[k]) / r + M / (r + s.p.ah))).sum(); W = C6.field(.01 * np.exp(HB * np.arange(N)), np.maximum(np.cumsum(S), 1e-300), s.p.a0, s.D0, s.p.eps) + float((y * (nn * F - S)).sum()); b = W5.books(x); o.append([t, K, U, W, b["lost"], b["pool"], float(S.sum() / Mc), float(y.max() / sc ** 2), num(x, "FLD")])
        if t < T_ - 1e-9: go(t + 1e-7, t + dt)
    o = np.array(o); H = o[:, 1:4].sum(1) + o[:, 5]; return dict(drift=float(np.abs(H - H[0]).max()), W=float(o[:, 3].max()), lost=float(o[-1, 4]), calm=float(o[:, 6].min()), deep=float(o[:, 7].max()), th=int((np.ctypeslib.as_array(x.th_now(), (n,)) > 0).sum()), H=(H - H[0]).tolist(), rows=o.tolist(), **note(x))
def hold(p, lam=None, depth=5., sc=50., n=6000):
    """(d) pressure over charge, from the speeds the program gives, as the random speed changes by 1 per cent with the depth held: M at the random speed where M is smallest, for a ball whose push is about `depth` s_c^2 deep"""
    lam = LAMS[p] if lam is None else lam; mass = 1e11
    for _ in range(40):  # charge of the ball for the depth asked at 12 kpc
        a = probe(p, lam, sc, n, mass, None); mass *= (depth / a["y"]) ** 1.2
        if abs(a["y"] / depth - 1) < .01: break
    X = np.exp(np.linspace(-4, 4, 40001)); t = X ** p; Z = 1 - 2 / 3 * depth / (1 + lam * depth) * p * p * X ** (p - 1) * (1 - t) / (1 + t) ** 3; f = probe(p, lam, sc, n, mass, X[Z.argmin()] ** .5); return dict(y=f["y"], M=f["M"], want=f["want"], x=float(X[Z.argmin()] ** .5))
def probe(p, lam, sc, n, mass, at):
    rng = np.random.default_rng(3); m = np.full(n, mass / n); R = 30. * ((np.arange(n) + .5) / n) ** (1 / 2); s = Q.Run("canonical", 1e9, R, m, lambda t: 1., lambda t: 1., y0=.08, v=np.zeros(n), streams=True, j=.35, tab=(0., 20. / Q.TU), cdt=.1); s.p.Ec, s.p.sc, s.p.form = 1e30, sc, 1; rule(p, lam); x = NEW[1]; W5.start(x, 1., 1, 1.); put(x, QZ=0., BAND=1., STP=6, HN=W6.H5); s.met, s.gone = np.zeros(n), np.zeros(1); sgn = np.where(np.arange(n) % 2, 1., -1.)
    def ask(sig):
        v = sgn * sig; s.L2 = (2 * sig * sig + 0 * R) * R * R; x.slow(C.byref(s.p), 0., 0., s.R, v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, s.j, 1e9, .05, s.met, s.gone); N = x.node_count(); r = .01 * np.exp(W6.H5 * np.arange(N)); y = arr(x, "node_y", N); al = arr(x, "al_now", n); i = np.abs(R - 12).argmin(); return float(np.interp(12, r, y)) / sc ** 2, sig * sig * (1 + al[i]), arr(x, "y_now", n)[i]
    y, _, _ = ask(1.)
    if at is None: return dict(y=y)
    sig = at * sc * np.sqrt(1 + lam * y); put(x, HOLDY=1); (_, a, yy), (_, b, _) = ask(sig * .99), ask(sig * 1.01); put(x, HOLDY=0); q = sig * sig; s2 = sc * sc + lam * yy; X = q / s2; t = X ** p; return dict(y=y, M=(b - a) / (q * (1.01 ** 2 - .99 ** 2)), want=1 - 2 / 3 * yy / s2 * p * p * X ** (p - 1) * (1 - t) / (1 + t) ** 3)
OWN = 1 / math.sqrt(2); HARD = dict(Mc=5e11, M=5e11, R0=100., L=.1, T_=2.)  # departure D1: a ball that does cross the band
def one(k):
    t = time.time(); a = k.split("_")
    if a[0] == "ball": o = ball(int(a[1]), **dict(page=dict(tau=1e9), free=dict(HARD, tau=1e9), full=dict(HARD), fine=dict(HARD, h=3.), fixed=dict(HARD, tau=1e9, lam=0.), wrongfree=dict(wrong=1, tau=1e9))[a[2]])
    if a[0] == "hold": o = hold(int(a[1])) if a[1] != "old" else hold(4, 0.)
    if k == "same_gal": a, b = galaxy("canonical", 1e9, 3, OWN, lam=0., keep=0)["d"], (W7.__setattr__("NEW", N7), W7.galaxy("canonical", 1e9, 3, OWN)["d"])[1]; o = float(np.abs(np.array(a) - np.array(b)).max())
    if k == "same_cl": a, b = cluster("clash", "canonical", .4, OWN, lam=0., keep=0, nodes=8.)["q"], (W7.__setattr__("NEW", N7), W7.cluster("clash", "canonical", .4, OWN, nodes=8.)["q"])[1]; o = float(np.abs(np.array(a) / np.array(b) - 1).max())
    if a[0] == "calm": a, b = galaxy("alt", 1e10, 5, OWN, n=int(a[1]), vtf=300 / (math.sqrt(3) * 1e7), sc=1e7)["d"], (W7.__setattr__("NEW", N7), W7.galaxy("alt", 1e10, 5, OWN, vtf=300 / (math.sqrt(3) * 1e7), sc=1e7)["d"])[1]; o = float(np.abs(np.array(a) - np.array(b)).max())
    return o, time.time() - t
def books_(o, tx): r = o["drift"] / (o["W"] + o["lost"]); return ok(r < .02, "%s: energy strays by %.4f of the largest field energy plus what was handed over (0.02 allowed); deepest push %.1f s_c^2, calm share at least %.2f, %d of 3000 thrown, %.0f passes a field, %d times the field lost its answer and jumped, %d fields not settled" % (tx, r, o["deep"], o["calm"], o["th"], o["its"], o["fold"], o["open"]))
if __name__ == "__main__":
    if sys.argv[1] == "MUTATE":
        p = int(sys.argv[2]); books_(one("ball_%d_wrongfree" % p)[0], "SABOTAGE, calm charge N F, power %d, no loss" % (2 * p)); s = "refused, exit 1" if bad else "NOT REFUSED"; print(s); open(HERE + "/gwp9_MUTATE.out", "w").write("\n".join(LG + [s, END]) + "\n"); sys.exit(1 if bad else 0)
    J = ["ball_%d_%s" % (p, w) for p in (4, 3, 2) for w in ("page", "free", "full", "fine", "fixed")] + ["hold_4", "hold_3", "hold_2", "hold_old", "same_gal"]
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        F = {k: ex.submit(one, k) for k in J}; R = {}
        for k in J: R[k] = F[k].result(); print("  done %s, %.0f s" % (k, R[k][1]), file=sys.stderr, flush=True)
        ok(R["same_gal"][0] == 0, "(a) no rise, GWP7's books: against GWP7's program, a galaxy differs by %.1e dex (0 asked; the cluster was not run, since (b) ends this try)" % R["same_gal"][0]); pick = None
        for p in (4, 3, 2):
            b0 = bad; g = [books_(R["ball_%d_%s" % (p, w)][0], "(b) power %d, lam %.1f, %s" % (2 * p, LAMS[p], tx)) for w, tx in (("page", "GWP6's ball, no loss"), ("free", "a ball that crosses the band, no loss"), ("full", "the same, loss and exchange"), ("fine", "the same, nodes 3 per cent apart"))]; o = R["ball_%d_fixed" % p][0]; LG.append("       for comparison, that ball with the switch at a fixed speed, no loss: strays by %.4f" % (o["drift"] / (o["W"] + o["lost"]))); print(LG[-1])
            if all(g) and pick is None: pick = p
            if not all(g): bad = b0; LG.append("  power %d does not keep the books: not used" % (2 * p)); print(LG[-1])
        ok(pick is not None, "steepness picked by the books alone: %s" % ("power %d, lam %.1f" % (2 * pick, LAMS[pick]) if pick else "none"))
        for k in ("hold_4", "hold_3", "hold_2"): o = R[k][0]; ok(abs(o["M"] - o["want"]) < .02 and o["M"] > 0, "(d) power %d, push %.2f s_c^2 deep, random speed %.2f of the local switch: M from the program's speeds %.3f, by the formula %.3f" % (2 * int(k[-1]), o["y"], o["x"], o["M"], o["want"]))
        o = R["hold_old"][0]; ok(abs(o["M"] - o["want"]) < .02 * abs(o["want"]) and o["M"] < 0, "    GWP7's switch there: %.3f, by the formula %.3f, below zero" % (o["M"], o["want"]))
        if pick: c = ex.submit(one, "calm_%d" % pick).result(); R["calm"] = c; ok(c[0] < .02, "(c) switch at 1e7 km/s, galaxy, alt, 1e10 Msun: against GWP7's program, largest difference %.4f dex (0.02 allowed)" % c[0])
    LG.append("seconds: " + ", ".join("%s %.0f" % (k, R[k][1]) for k in R)); LG.append("ALL PASS" if not bad else "%d FAILED" % bad); print("\n".join(LG[-2:])); json.dump(dict(pick=pick, balls={k: v[0] for k, v in R.items() if k.startswith("ball")}), open(HERE + "/gwp9_check.json", "w")); open(HERE + "/gwp9_check.out", "w").write("\n".join(LG + [END]) + "\n"); sys.exit(1 if bad else 0)

"""GWP12 known answers (FROZEN_CRITERIA.md section 4).  python3 -W ignore -B gwp12_check.py N -> gwp12_check.out   |   MUTATE -> gwp12_MUTATE.out, exit 1: what breaks frees nothing
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import time, json; from concurrent.futures import ProcessPoolExecutor
from gwp12_lib import *; import gwp6_check as C6; LG = []; bad = 0
def ok(c, s):
    global bad; bad += not c; s = ("PASS " if c else "FAIL ") + s; print(s, flush=True); LG.append(s); return c
def info(c, s): s = "     for information, " + ("" if c else "above the line, ") + s; print(s, flush=True); LG.append(s)
def gas(n=4000, s=150., k=50., wb=1e9, rest=0., mix=0, steps=1, odds=.03, seed=1, y=0., free=0., frees=1.):
    """a gas at rest in one place (r about 100 kpc), random speed s in one direction, odds of a meeting per charge as given; mix: half the shells 15 times heavier"""
    x = NEW[1]; g = np.random.default_rng(seed); b = int(math.log(100 / .02) / math.log(1.1)); lo, hi = .02 * 1.1 ** b, .02 * 1.1 ** (b + 1); r = g.uniform(lo ** 3, hi ** 3, n) ** (1 / 3); m = np.full(n, 1e7); m[: n // 2 if mix else 0] = 1.5e8; vol = 4 / 3 * math.pi * (hi ** 3 - lo ** 3)
    v = g.normal(0, s, n); l2 = r * r * s * s * -2 * np.log(1 - g.random(n)); cf = np.ones(n); cf[g.random(n) < free] = 0; law(x, dict(k=k, wb=wb, rest=rest, frees=frees)); x.books_reset(C.c_ulonglong(seed)); wm = 4 * s / math.sqrt(math.pi); Mt = (m * cf).sum(); h = odds / (k * CM2G * wm * Mt / vol); P = lambda a: a.ctypes.data_as(C.POINTER(C.c_double)); Y = np.full(n, y); E = lambda: .5 * (m * (v * v + l2 / r ** 2)).sum(); e0, p0 = E(), (m * v).sum()
    x.box.argtypes = [C.c_int] + [C.POINTER(C.c_double)] * 6 + [C.c_double, C.c_long]; x.box.restype = None; x.box(n, P(r), P(v), P(l2), P(m), P(cf), P(Y), h / steps, steps); hit = arr(x, "wmx", n) > 0; A = m > 2e7
    return dict(rate=float((m * hit).sum() / Mt / (1 - math.exp(-odds))), heavy=float(hit[A].mean() / (1 - math.exp(-odds))) if mix else 0., light=float(hit[~A].mean() / (1 - math.exp(-odds))), soft=num(x, "NSOFT"), brk=num(x, "NBRK"), heat=num(x, "HEAT"), gain=num(x, "GAIN"), dE=E() - e0, dp=(m * v).sum() - p0, e0=e0, free=float((cf < .5).mean()), events=(num(x, "NSOFT") + num(x, "NBRK")) / Mt / (.5 * odds), expect=.5 * odds * Mt)
def ball(sc=1e7, T_=3., n=3000, Mc=1e11, M=1e10, h=5., seed=7, stp=6., cdt=.1, dt=.1, R0=150., L_=.02, uneq=1., **o):
    """GWP9's lone ball, at rest: motion, gravity, field energy on the nodes, and the warmth of the meetings. uneq: the last shell's charge over the first's"""
    HB = math.log(1 + h / 100); w = uneq ** (np.random.default_rng(3).permutation(n) / (n - 1)); m = Mc * w / w.sum(); q = np.cumsum(m); R = R0 * ((q - .5 * m) / Mc) ** (1 / 3); s = Q.Run("canonical", M, R, m, lambda t: 1., lambda t: 1., y0=.08, v=np.zeros(n), streams=True, j=.35, tab=(0., 20. / Q.TU), cdt=cdt * fine(h)); s.p.Ec, s.p.sc, s.p.form = 1e30, sc, 1
    S.rule(); x = NEW[1]; law(x, o); s.L2 = L_ * Q.G * (q + M) * s.R; s.met, s.gone = np.zeros(n), np.zeros(1); put(x, QZ=0., BAND=1., STP=stp / fine(h), HN=HB); W5.start(x, 1e6, seed, 1.); a = []; go = lambda ta, tb: x.slow(C.byref(s.p), ta / Q.TU, tb / Q.TU, s.R, s.v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, s.j, 1e7, .05, s.met, s.gone)
    for t in np.arange(0, T_ + 1e-9, dt):
        go(t, t + 1e-7); N = x.node_count(); Z, y = arr(x, "node_calm", N), arr(x, "node_y", N); k = np.argsort(s.R, kind="stable"); r, v, l, q = s.R[k], s.v[k], s.L2[k], np.cumsum(s.m[k])
        K = .5 * (s.m[k] * (v * v + l / (r * r))).sum(); U = -(Q.G * s.m[k] * ((q - .5 * s.m[k]) / r + M / (r + s.p.ah))).sum(); W = C6.field(.01 * np.exp(HB * np.arange(N)), np.maximum(np.cumsum(Z), 1e-300), s.p.a0, s.D0, s.p.eps); a.append([t, K, U, W, num(x, "HEAT"), float(Z.sum() / Mc), num(x, "GAIN"), num(x, "NSOFT") / Mc, num(x, "NBRK") / Mc])
        if t < T_ - 1e-9: go(t + 1e-7, t + dt)
    a = np.array(a); H = a[:, 1:5].sum(1); return dict(stray=float(np.abs(H - H[0]).max() / (a[:, 3].max() + a[-1, 4] + a[-1, 6])), calm=float(a[-1, 5]), soft=float(a[-1, 7]), brk=float(a[-1, 8]), warm=float(a[-1, 4] / a[:, 3].max()), gain=float(a[-1, 6] / a[:, 3].max()), odds=num(x, "ODDS"), pool=W5.books(x)["pool"], thrown=W5.books(x)["thrown"])
HARD = dict(Mc=5e11, M=5e11, R0=100., L_=.1, T_=2., wb=400.); BALL = dict(still=dict(k=0.), soft=dict(), brk=HARD, half=dict(HARD, h=2.5), un=dict(HARD, uneq=100.), softun=dict(uneq=100.), dense=dict(HARD, k=200.), mutate=dict(HARD, frees=0.))
def plain():
    """GWP9's cluster program and this one, both built without the compiler's freedom to reorder sums"""
    out = []; src = open(W7.BIG + "/gwp7_cluster.c").read()
    for tag, txt in (("old", S.change("gwp_cluster.c", src)), ("new", change("gwp_cluster.c", src))):
        c, o = "%s/plain_%s_%d.c" % (BIG, tag, os.getpid()), "%s/plain_%s_%d.dylib" % (BIG, tag, os.getpid()); open(c, "w").write(txt); subprocess.check_call(["clang", "-O3", "-shared", "-fPIC", "-o", o, c, "-lm"]); x = C.CDLL(o); x.gwp_run.restype = C.c_long; x.sct_now.restype = C.c_double; x.books_reset.argtypes = [C.c_ulonglong]; x.th_now.restype = C.POINTER(C.c_int)
        for k in ("tr_now", "node_calm", "node_y", "node_q", "node_n", "al_now", "y_now", "cf_now") + (("wmx", "warm", "rbr") if tag == "new" else ()): getattr(x, k).restype = C.POINTER(C.c_double)
        for k in ("books_lost", "books_thrown", "books_pool"): getattr(x, k).restype = C.c_double
        out.append(x); os.remove(c); os.remove(o)
    return out
def zero(kind):
    """known answer (c), AMENDMENT_A1.md: k = 0 against GWP9's own program with its switch, loss and throws beyond reach exactly"""
    kw = dict(sc=1e30, tau=1e30, vtf=1e6); q = []; pr = (OLD, NEW) if kind == "gal" else tuple((x, NEW[1]) for x in plain())
    for i, prog in enumerate(pr):
        S.NEW = prog
        if i: law(prog[0], dict(k=0.)); law(prog[1], dict(k=0.))
        p = S.galaxy("canonical", 1e11, 1, 1., **kw) if kind == "gal" else S.cluster("xcop", "canonical", .25, 1., **kw); q.append(np.array(p["d"] if kind == "gal" else np.log10(np.maximum(p["q"], 1e-9)), float))
    x = pr[1][1 if kind == "gal" else 0]; return dict(off=float(np.abs(q[0] - q[1]).max()), met=num(x, "NSOFT") + num(x, "NBRK"))
def one(k):
    t = time.time(); a = k.split("_")
    if a[0] == "zero": o = zero(a[1])
    if a[0] == "ball": o = ball(**BALL[a[1]])
    if a[0] == "gas":
        kw = dict(soft=dict(), brk=dict(wb=450.), mix=dict(mix=1), long=dict(steps=20, odds=.6), push=dict(wb=450., y=2e4), some=dict(free=.5), spring=dict(rest=.3))[a[1]]; z = [gas(seed=i, **kw) for i in range(200 if a[1] != "long" else 40)]; o = {k: float(np.mean([y[k] for y in z])) for k in z[0]}; o["err"] = {k: float(np.std([y[k] for y in z]) / math.sqrt(len(z))) for k in z[0]}
    return o, time.time() - t
if __name__ == "__main__":
    if sys.argv[1] == "MUTATE":
        o = one("ball_mutate")[0]; ok(o["stray"] < .01, "SABOTAGE, what breaks frees nothing: energy strays by %.4f of field + warmth + freed (0.01 allowed); %.2f of the charge broke" % (o["stray"], 1 - o["calm"])); s = "refused, exit 1" if bad else "NOT REFUSED"; print(s); open(HERE + "/gwp12_MUTATE.out", "w").write("\n".join(LG + [s, END]) + "\n"); sys.exit(1 if bad else 0)
    J = ["zero_gal", "zero_cl"] + ["gas_" + x for x in ("soft", "brk", "mix", "long", "push", "some", "spring")] + ["ball_" + x for x in ("still", "soft", "softun", "brk", "half", "un", "dense")]
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: R = dict(zip(J, ex.map(one, J)))
    g = lambda k: R["gas_" + k][0]; s = 150.; near = lambda a, b, tol: abs(a / b - 1) < tol
    a = g("soft"); ok(near(a["events"], 1, .02), "(a) gas at rest: meetings over the textbook number density k <w> / 2 with <w> = 4 s / root pi: %.4f +- %.4f (within 0.02)" % (a["events"], a["err"]["events"])); w = a["heat"] / (a["soft"] * 2 * s * s); ok(near(w, 1, .02), "    warmth per meeting over 2 m s^2: %.4f (within 0.02)" % w); ok(near(-a["dE"], a["heat"], .02), "    motion lost over warmth gained: %.4f" % (-a["dE"] / a["heat"]))
    a = g("brk"); x = 450. ** 2 / (4 * s * s); f = a["brk"] / (a["brk"] + a["soft"]); e = (1 + x) * math.exp(-x); ok(near(f, e, .03), "    share of meetings at 450 km/s or more: %.4f, textbook (1 + x) exp(-x) with x = w^2 / 4 s^2: %.4f (within 0.03)" % (f, e))
    a = g("mix"); ok(near(a["heavy"], 1, .03) and near(a["light"], 1, .03), "    half the shells 15 times heavier: share of heavy shells and of light shells that met over the expected one: %.4f, %.4f (within 0.03)" % (a["heavy"], a["light"])); ok(near(-a["dE"], a["heat"], .03), "    motion lost over warmth gained there, in the mean: %.4f +- %.4f (within 0.03)" % (-a["dE"] / a["heat"], a["err"]["dE"] / a["heat"]))
    a = g("some"); ok(near(a["events"], 1, .03), "    half the charge free: only the calm half meets: %.4f of the expected number (within 0.03)" % a["events"])
    a = g("push"); ok(near(a["dE"] + a["heat"], a["gain"], .02), "    breaking at a push of 2e4 (km/s)^2: motion gained plus warmth over the push's energy freed: %.4f (within 0.02)" % ((a["dE"] + a["heat"]) / a["gain"]))
    a = g("spring"); w = a["heat"] / (a["soft"] * 2 * s * s * (1 - .09)); ok(near(w, 1, .02), "    meetings that give back 0.3 of the speed: warmth over 2 m s^2 (1 - 0.09): %.4f (within 0.02)" % w)
    a = g("long"); LG.append("     for information: after 0.6 meetings a charge in 20 steps the gas has lost %.3f of its motion" % (-a["dE"] / a["e0"])); print(LG[-1])
    for k, tx in (("still", "no meetings"), ("soft", "soft meetings only"), ("softun", "the same, shells of unequal charge, 1 to 100 (not used in any run that votes)"), ("brk", "soft and breaking meetings"), ("half", "the same, nodes and steps half as wide"), ("un", "the same, shells of unequal charge, 1 to 100 (not used in any run that votes)"), ("dense", "the same, four times as many meetings")): o = R["ball_" + k][0]; t = .01; vote = k not in ("un", "softun"); (ok if vote else info)(o["stray"] < t, "(b) lone ball, %s: energy strays by %.4f of field + warmth + freed (%.2f allowed); calm at the end %.2f; soft meetings a charge %.2f, breaking %.2f; warmth %.2f, freed %.2f of the field energy; odds of a meeting in one step at most %.2f" % (tx, o["stray"], t, o["calm"], o["soft"], o["brk"], o["warm"], o["gain"], o["odds"]))
    for k, tx in (("gal", "galaxy of 1e11 Msun, history 1"), ("cl", "X-COP-like cluster, history 0.25")): o = R["zero_" + k][0]; ok(o["off"] < 1e-9 and o["met"] == 0, "(c) no meetings (k = 0): GWP9's program with its rules beyond reach comes back, %s: worst %.1e dex (A1: 1e-9 allowed)" % (tx, o["off"]))
    ok(all(abs(R["ball_" + k][0]["thrown"]) == 0 for k in ("still", "soft", "brk", "half", "dense")), "    nothing is thrown by the old rules")
    LG.append("seconds: " + ", ".join("%s %.0f" % (k, R[k][1]) for k in J)); LG.append("ALL PASS" if not bad else "%d FAILED" % bad); print("\n".join(LG[-2:])); open(HERE + "/gwp12_check.out", "w").write("\n".join(LG + [END]) + "\n"); sys.exit(1 if bad else 0)

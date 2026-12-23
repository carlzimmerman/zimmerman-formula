"""GWP9 second try, known answers (AMENDMENT_A1.md section 4).  python3 -W ignore -B gwp9s_check.py N -> gwp9s_check.out   |   MUTATE -> gwp9s_MUTATE.out, exit 1: changes of state are not paid
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import time, json; from concurrent.futures import ProcessPoolExecutor
from gwp9s_lib import *; import gwp6_check as C6; LG = []; bad = 0
def ok(c, s):
    global bad; bad += not c; s = ("PASS " if c else "FAIL ") + s; print(s, flush=True); LG.append(s); return c
def ball(sc=100., tau=2., T_=5., n=3000, Mc=1e11, M=1e10, h=5., seed=7, stp=6., cdt=.1, dt=.1, R0=150., L=.02, **k):
    """GWP7's lone ball: motion, gravity, field energy on the nodes and pools"""
    HB = math.log(1 + h / 100); m = np.full(n, Mc / n); q = np.cumsum(m); R = R0 * ((q - .5 * m) / Mc) ** (1 / 3); s = Q.Run("canonical", M, R, m, lambda t: 1., lambda t: 1., y0=.08, v=np.zeros(n), streams=True, j=.35, tab=(0., 20. / Q.TU), cdt=cdt * fine(h)); s.p.Ec, s.p.sc, s.p.form = 1e30, sc, 1
    rule(**k); x = NEW[1]; s.L2 = L * Q.G * (q + M) * s.R; s.met, s.gone = np.zeros(n), np.zeros(1); put(x, QZ=0., BAND=1., STP=stp / fine(h), HN=HB); W5.start(x, 1., seed, 1.); o = []; go = lambda a, b: x.slow(C.byref(s.p), a / Q.TU, b / Q.TU, s.R, s.v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, s.j, tau / Q.TU if tau < 1e8 else 1e9, .05, s.met, s.gone)
    for t in np.arange(0, T_ + 1e-9, dt):
        go(t, t + 1e-7); N = x.node_count(); S, y = arr(x, "node_calm", N), arr(x, "node_y", N); k = np.argsort(s.R, kind="stable"); r, v, l, q = s.R[k], s.v[k], s.L2[k], np.cumsum(s.m[k])
        K = .5 * (s.m[k] * (v * v + l / (r * r))).sum(); U = -(Q.G * s.m[k] * ((q - .5 * s.m[k]) / r + M / (r + s.p.ah))).sum(); W = C6.field(.01 * np.exp(HB * np.arange(N)), np.maximum(np.cumsum(S), 1e-300), s.p.a0, s.D0, s.p.eps); b = W5.books(x); o.append([t, K, U, W, b["lost"], b["pool"], float(S.sum() / Mc), float(y.max() / sc ** 2)])
        if t < T_ - 1e-9: go(t + 1e-7, t + dt)
    o = np.array(o); H = o[:, 1:4].sum(1) + o[:, 5]; return dict(drift=float(np.abs(H - H[0]).max()), W=float(o[:, 3].max()), lost=float(o[-1, 4]), calm=float(o[:, 6].min()), last=float(o[-1, 6]), deep=float(o[:, 7].max()), th=int((np.ctypeslib.as_array(x.th_now(), (n,)) > 0).sum()), al=float(np.abs(arr(x, "al_now", n)).max()), H=(H - H[0]).tolist(), rows=o.tolist(), **note(x))
OWN = 1 / math.sqrt(2); HARD = dict(Mc=5e11, M=5e11, R0=100., L=.1, T_=2.); BALL = dict(page=dict(tau=1e9), free=dict(HARD, tau=1e9, cdt=.05), full=HARD, fine=dict(HARD, h=3.), pagefull=dict(), mutate=dict(HARD, free=1))
def one(k):
    t = time.time(); a = k.split("_")
    if a[0] == "ball": o = ball(**BALL[a[1]])
    if a[0] == "gal": f, M, i = (("canonical", 1e10, 5), ("alt", 1e11, 3))[int(a[1])]; o = [galaxy(f, M, i, OWN, free=1, fast=1)["d"], None]; use5(); o[1] = W5.galaxy(f, M, i)["d"]; W7.use(NEW); o = float(np.abs(np.array(o[0]) - np.array(o[1])).max())
    if a[0] == "cl": o = cluster(a[1], "canonical", .4, OWN, free=1, fast=1)["q"] if a[2] == "new" else (use5(), W5.cluster(a[1], "canonical", .4)["q"])[1]
    return o, time.time() - t
def use5(): W4.NEW = W5.NEW; L.CL, L.GA = W5.NEW
def books_(o, tx): r = o["drift"] / (o["W"] + o["lost"]); return ok(r < .02, "%s: energy strays by %.4f of the largest field energy plus what was handed over (0.02 allowed); deepest push %.1f s_c^2, calm share least %.2f, at the end %.2f, %d of 3000 thrown; freed by stirring %.2f, paid by pools %.2f, by own motion %.2f, refused %.2f (over the largest field energy)" % (tx, r, o["deep"], o["calm"], o["last"], o["th"], *(o[k] / o["W"] for k in ("got", "paid", "own", "short"))))
if __name__ == "__main__":
    if sys.argv[1] == "MUTATE":
        books_(one("ball_mutate")[0], "SABOTAGE, changes of state are not paid"); s = "refused, exit 1" if bad else "NOT REFUSED"; print(s); open(HERE + "/gwp9s_MUTATE.out", "w").write("\n".join(LG + [s, END]) + "\n"); sys.exit(1 if bad else 0)
    import gwp_grid as G; CL = "clusters" in sys.argv; J = ["ball_page", "ball_pagefull", "ball_free", "ball_full", "ball_fine", "gal_0", "gal_1"] + ["cl_%s_%s" % (k, w) for k in ("xcop", "clash") for w in ("new", "old")] * CL
    with ProcessPoolExecutor(int(sys.argv[2])) as ex:
        F = {k: ex.submit(one, k) for k in J}; R = {}
        for k in J: R[k] = F[k].result(); print("  done %s, %.0f s" % (k, R[k][1]), file=sys.stderr, flush=True)
    for i, tx in enumerate(("canonical, 1e10 Msun", "alt, 1e11 Msun")): ok(R["gal_%d" % i][0] < .02, "(a) changes free and at once, galaxy, %s: against GWP5's program, largest difference %.4f dex (0.02 allowed)" % (tx, R["gal_%d" % i][0]))
    if CL: d = [G.score("canonical", *[dict(q=R["cl_%s_new" % k][0]) for k in ("xcop", "clash")], key=r)[0] - G.score("canonical", *[dict(q=R["cl_%s_old" % k][0]) for k in ("xcop", "clash")], key=r)[0] for r in (100., 300.)]; ok(max(map(abs, d)) < .3, "(a) the same, clusters, canonical, history 0.4: C differs by %+.2f at 100 kpc, %+.2f at 300 kpc (0.3 allowed)" % tuple(d))
    for k, tx in (("page", "GWP6's ball, no loss"), ("pagefull", "GWP6's ball, loss and exchange"), ("free", "a ball that is stirred and calms, no loss, half the step (departure S1)"), ("full", "the same, loss and exchange"), ("fine", "the same, nodes 3 per cent apart")): books_(R["ball_" + k][0], "(b) " + tx)
    a = max(R[k][0]["al"] for k in R if k.startswith("ball")); ok(a < 1e-3, "(c) the state puts no force on the motion: largest share by which any speed differs from its motion %.1e, so M = 1 (0.001 allowed)" % a)
    LG.append("seconds: " + ", ".join("%s %.0f" % (k, R[k][1]) for k in R)); LG.append("ALL PASS" if not bad else "%d FAILED" % bad); print("\n".join(LG[-2:])); open(HERE + "/gwp9s_check%s.out" % ("" if CL else "_first"), "w").write("\n".join(LG + [END]) + "\n"); sys.exit(1 if bad else 0)

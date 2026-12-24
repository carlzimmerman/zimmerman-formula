"""GFL1 known answers (FROZEN_CRITERIA.md section 5), before any voting run.
  python3 -W ignore -B gfl1_check.py laid FOOTING     (d) a halo laid on the law, 3 Gyr       -> _external_data/gfl1/laid_*.json
  python3 -W ignore -B gfl1_check.py round FOOTING    (e) the round start of GWP14's history 1 -> _external_data/gfl1/round_*.json
  python3 -W ignore -B gfl1_check.py                  (a) (b) (c), and reads (d) (e)           -> gfl1_check.out
  python3 -W ignore -B gfl1_check.py MUTATE half|nopush   sabotages, must end with exit 1       -> gfl1_MUTATE_*.out
Information only; adopts nothing; kappa = 1/2, 5.41 FITTED; footings never pooled."""
from gfl1_lib import *
LG, BAD = [], []; ARG = sys.argv[1:]; MUT = ARG[1] if ARG[:1] == ["MUTATE"] else ""
def say(ok, s): LG.append(("PASS " if ok else "FAIL ") + s); print(LG[-1], flush=True); BAD.append(s) if not ok else None
VOTE = lambda f, M=MB: np.array([r * (M / 1e11) ** .5 for r in (10., 15., 20., 30., 40., 50., 60.)] + [EDGE[f, M] / 2, EDGE[f, M]])
at = lambda f, r, c, M=MB: np.interp(np.log(VOTE(f, M)), np.log(r), miss(f, np.array(r), c, M))
def laid(f, mc=2.2e7, n=1., seed=3):
    """cold charge at rest where the push carries it: a0 E(D) = g_N + a0 D"""
    D = np.geomspace(1.0001 * Y0 / (1 + Y0), .9999, 200000); b = L3.push(D, Y0 / (1 + Y0), ETA) - D; r = np.geomspace(.05, n * EDGE[f, MB], 4000); d = np.interp(Q.gb(MB, r) / A0[f], b, D); q = np.maximum.accumulate(d * A0[f] * r * r / G); N = int(q[-1] / mc); g = np.random.default_rng(seed); R = np.interp((np.arange(N) + .5) / N * q[-1], q, r); z = g.normal(size=(N, 3)); x = z / np.sqrt((z * z).sum(1))[:, None] * R[:, None]; return x, np.zeros((N, 3)), np.full(N, q[-1] / N), np.ones(N, bool)
def roundstart(X=20., a=.5, zi=40., n=128, M=MB):
    """GWP14's history: every shell turns when the usual growth says. heq4_lib.grown's radii, on a grid of points"""
    L = box(X, M); u = (np.arange(n) + .5) * L / n - L / 2; g = np.stack(np.meshgrid(u, u, u, indexing="ij"), -1); bl = g.reshape(n // 2, 2, n // 2, 2, n // 2, 2, 3).transpose(0, 2, 4, 1, 3, 5, 6).reshape(-1, 8, 3); rb = np.linalg.norm(bl.mean(1), axis=1); R0 = lambda k: (3 * k * X * M * (1 + F) / F / (4 * math.pi * T.RM * 1e9)) ** (1 / 3); fi = rb < R0(1.3); co = ~fi & (rb < R0(5.)); y = np.concatenate([bl[fi].reshape(-1, 3), bl[co].mean(1)]); m = T.RM * 1e9 * (L / n) ** 3; mm = np.r_[np.full(8 * fi.sum(), m), np.full(co.sum(), 8 * m)]; fine = mm < 2 * m
    s = np.linalg.norm(y, axis=1); q = 4 * math.pi / 3 * T.RM * 1e9 * s ** 3 * L3.FC; z = np.clip(-np.log(np.minimum(q / (X * M), 1)) / a, 0, 10); zz = np.linspace(0, 10, 400); de = np.interp(z, zz, Q.delta_of(np.array([Q.t_of_z(k) for k in zz]) / 2, zi)); d1 = float(Q.delta_of(np.array([Q.t_of_z(0.)]) / 2, zi)[0]); de = np.where(q > X * M, 1 + (d1 - 1) * np.maximum(q / (X * M), 1.) ** -.6, de); R = (3 * q / L3.FC / (4 * math.pi * Q.RHO0 * (1 + zi) ** 3 * de)) ** (1 / 3); x = y * (R / s)[:, None]; return x, Hof(1 / (1 + zi)) * x, mm, fine
def keep(p, o): json.dump({k: v for k, v in o.items() if k[0] != "_"}, open(p + ".tmp", "w")); os.replace(p + ".tmp", p)
if ARG[:1] == ["laid"]:
    f = ARG[1]; o = run(laid(f), f, Law(), still=3.); keep(BIG + "/laid_%s.json" % f, o); print(f, np.round(at(f, o["r"], o["c"]), 3), o["meetings"], "%.0f s" % o["sec"]); sys.exit()
if ARG[:1] == ["round"]:
    f = ARG[1]; o = run(roundstart(), f, Law(), jt=.35, zi=40., snaps=(), log=lambda s: print(s, flush=True)); keep(BIG + "/round_%s.json" % f, o); print(f, np.round(at(f, o["r"], o["c"]), 3), o["meetings"], "%.0f s" % o["sec"]); sys.exit()
def gas(N, s, P, seed=1, free=0., stream=0., **k):
    """N charges at rest in a periodic box of unit weight and density 1/kx, so that P is the meetings each asks for"""
    g = np.random.default_rng(seed); Lb = N ** (1 / 3); x = g.random((N, 3)) * Lb; v = g.normal(size=(N, 3)) * s; law = Law(seed=seed, **k); calm = g.random(N) >= free; d, j = cKDTree(x, boxsize=Lb).query(x, 33); rho = 31 / (4 / 3 * math.pi * d[:, -1] ** 3); return x, v, calm, law, rho, j[:, 1:]
from math import erfc
if MUT != "nopush":
    N, s = 400000, 250.; x, v, calm, law, rho, nb = gas(N, s, .03, half=MUT == "half"); law.wb = 1e9; law.meet(v, calm, np.arange(N), .1 * rho, nb); n = law.n
    say(abs(2 * n["got"] / N / .1 - 1) < .03, "(a) gas at rest: meetings a charge over density x K x 200 km/s x time: %.4f (within 0.03)" % (2 * n["got"] / N / .1)); say(abs(n["warm"] / n["touch"] / (1.5 * s * s * law.q * (2 - law.q)) - 1) < .03, "    warmth a touch over 1.5 s^2 q (2 - q): %.4f (within 0.03)" % (n["warm"] / n["touch"] / (1.5 * s * s * law.q * (2 - law.q)))); say(n["dp"] < 1e-9, "(c) momentum at a touch changes by %.1e km/s at most" % n["dp"])
    x, v, calm, law, rho, nb = gas(N, 300., .03); law.meet(v, calm, np.arange(N), .03 * rho, nb); X_ = 900 / 600.; w = erfc(X_) + 2 * X_ * math.exp(-X_ ** 2) / math.sqrt(math.pi); say(abs(law.n["broke"] / law.n["got"] - w) < .01, "    share of meetings at w_b or faster: %.4f, textbook %.4f (within 0.01)" % (law.n["broke"] / law.n["got"], w))
    x, v, calm, law, rho, nb = gas(N, 100., .1, free=.5); v0 = v.copy(); law.meet(v, calm, np.arange(N), .1 * rho, nb); fr = law.n["touch"] / (N * .1 * .5 * .5 / 2); say(abs(fr - 1) < .03 and (v[~calm] == v0[~calm]).all(), "    half the charge free: touches over those expected between calm charge only: %.4f (within 0.03); free charge untouched" % fr)
    x, v, calm, law, rho, nb = gas(N, 1e5, .03, free=.5); v0 = v.copy(); law.meet(v, calm, np.arange(N), .03 * rho, nb); fr = law.n["charges"] / (N * .5 * .03); say(abs(fr - 1) < .03 and (v == v0).all(), "    all meetings fast: calm charge broken over that expected on calm and free charge: %.4f (within 0.03); no speed changed" % fr)
    x, v, calm, law, rho, nb = gas(100000, 100., 10.); law.wb = 1e9; law.meet(v, calm, np.arange(100000), 10. * rho, nb); fr = law.n["got"] / law.n["want"]; say(abs(fr - 1) < .03, "    ten meetings a charge in one round: meetings made over meetings asked: %.4f (within 0.03)" % fr)
    x, v, calm, law, rho, nb = gas(N, 0., .1); st = np.random.default_rng(5).random(N) < .01; v[st] = [250., 0, 0]; law.wb = 1e9
    for _ in range(100): law.meet(v, calm, np.arange(N), 1 / law.q / 100 * np.ones(N), nb)
    say(abs(v[st, 0].mean() / 250 / math.exp(-.5) - 1) < .03, "(b) drag: a thin stream after q K x density x 200 km/s x time = 1 keeps %.4f of its speed, exp(-1/2) = %.4f (within 0.03)" % (v[st, 0].mean() / 250, math.exp(-.5)))
for f in FT:
    if MUT == "half": break
    if MUT == "nopush": o = run(laid(f), f, Law(), push=False, still=1.)
    else: o = json.load(open(BIG + "/laid_%s.json" % f))
    d = at(f, o["r"], o["c"]); say(bool((abs(d[:-1]) < .03).all() and abs(d[-1]) < .06), "(d) %s, halo laid on the law, %s Gyr: d at 10 15 20 30 40 50 60 kpc, R/2, R: %s (0.03; at R 0.06)" % (f, "1" if MUT else "3", " ".join("%+.3f" % a for a in d)))
if not MUT:
    for f in FT:
        o = json.load(open(BIG + "/round_%s.json" % f)); z = json.load(open(ROOT + "/_external_data/gwp14/gal/%s_1e+11_1_main.json" % f)); e = np.interp(np.log(VOTE(f)), np.log(z["rr"]), z["d"]); d = at(f, o["r"], o["c"]); say(bool((abs(d - e)[:-1] < .06).all() and abs(d - e)[-1] < .10), "(e) %s, round start: d here %s | GWP14 %s (0.06; at R 0.10)" % (f, " ".join("%+.3f" % a for a in d), " ".join("%+.3f" % a for a in e))); n = o["meetings"]; say(abs(n["got"] / n["want"] - 1) < .03, "(f)     meetings made over meetings asked %.4f, most in one round %.1f" % (n["got"] / n["want"], n["most"]))
LG += ["ALL PASS" if not BAD else "%d FAIL" % len(BAD), END]; print("\n".join(LG[-2:])); open(HERE + "/gfl1_%s.out" % ("MUTATE_" + MUT if MUT else "check"), "w").write("\n".join(LG) + "\n"); sys.exit(1 if BAD else 0)

"""LGR2 known answers (a) to (d) and the sabotage (FROZEN_CRITERIA.md section 5).
  python3 -W ignore -B lgr2_check.py back    -> the run of (d): group2 canonical start 21 with GWP13's law, into _external_data/lgr2/runs
  python3 -W ignore -B lgr2_check.py         -> lgr2_check.out        python3 -W ignore -B lgr2_check.py MUTATE half -> lgr2_MUTATE_half.out, exit 1
Information only; adopts nothing; kappa = 1/2, 5.41 FITTED; footings never pooled."""
from lgr2_lib import *
from math import erfc
if "back" in sys.argv: go("group2", "canonical", 21, "_gwp13", law=GWP13); sys.exit()
MU = "half" if "MUTATE" in sys.argv else ""; LG, BAD = [], []; OUT = HERE + ("/lgr2_MUTATE_half.out" if MU else "/lgr2_check.out"); t0 = time.time(); Q = .15
def P(s): print(s, flush=True); LG.append(s)
def ok(c, s): P(("PASS " if c else "FAIL ") + s); BAD.append(s) if not c else None
def gas(s, wb, half=False, N=2000000, P0=.03, seed=3):
    """LGR1's gas at rest: N charges in a box, speeds s in each direction; those well inside may meet"""
    g = np.random.default_rng(seed); m = 1e9; rho = 1e6; L = (N * m / rho) ** (1 / 3); x = g.random((N, 3)) * L; v = g.normal(size=(N, 3)) * s; calm = np.ones(N, bool); calm[g.permutation(N)[:N // 2]] = not half; law = Law(wb=wb, seed=seed, half=bool(MU)); at = np.flatnonzero(((x > .1 * L) & (x < .9 * L)).all(1) & calm); r, nb = law.density(x, m, at); c0, v0 = calm.copy(), v.copy(); b = law.meet(x, v, calm, m, at, r, nb, P0 / (law.kx * rho), None); return law, at, P0, c0, v0, v, calm, b
law, at, p, c0, v0, v, calm, b = gas(300., 1e9); a = law.n; per = 2 * a["soft"] / len(at); w = a["warm"] / a["soft"] / 300. ** 2; T = 1.5 * Q * (2 - Q)
ok(abs(per / p - 1) < .03, "(a) all calm: meetings per charge %.5f, density x K x 200 km/s x time %.5f (0.03 allowed)" % (per, p)); ok(abs(w / T - 1) < .03, "(a) warmth per touch %.4f s^2, 1.5 q (2 - q) = %.4f (0.03)" % (w, T))
e = float(((v0 ** 2).sum() - (v ** 2).sum()) / 2); ok(abs(e / a["warm"] - 1) < 1e-6, "(a) motion lost over warmth written down %.6f" % (e / a["warm"]))
z = float(np.abs((v - v0).sum(0)).max()); ok(max(a["dp"], z) < 1e-6, "(c) largest change of a pair's sum of speeds at a touch %.1e km/s, of the whole gas %.1e (1e-6 allowed)" % (a["dp"], z))
for s, half in ((300., False), (420., False), (420., True)):                                        # six gases each: one alone holds too few meetings for the lines (DEPARTURES D2)
    R = []; A = dict(soft=0, broke=0, passed=0, at=0); y = 900 / (2 * s); th = erfc(y) + 2 * y * math.exp(-y * y) / math.sqrt(math.pi); nm = "(a) speeds %.0f km/s%s: " % (s, ", half the charge free" if half else ""); good, nb_ = True, 0
    for sd in range(3, 9):
        law, at, p, c0, v0, v, calm, b = gas(s, 900., half, seed=sd); a = law.n; A["at"] += len(at); nb_ += len(b); good &= len(b) == a["ny"] == (calm != c0).sum() and not calm[b].any()
        for k in ("soft", "broke", "passed"): A[k] += a[k]
    al = A["soft"] + A["broke"] + A["passed"]
    ok(abs(A["broke"] / al - th) < .01, nm + "share of meetings at w_b or faster %.4f, textbook %.4f (0.01)" % (A["broke"] / al, th)); per, w = (al / A["at"], .75) if half else (2 * al / A["at"], 1.); ok(abs(per / p / w - 1) < .03, nm + "meetings per calm charge over the odds %.4f, expected %.2f (0.03)" % (per / p, w))
    if half: z = A["soft"] / (A["soft"] + A["passed"]); ok(abs(z * 3 - 1) < .03, nm + "of the slow ones %.4f are with calm charge, 1/3 (0.03)" % z)
    ok(good, nm + "every calm charge in a breaking is free afterwards, and none else: %d" % nb_)
law, at, p, c0, v0, v, calm, b = gas(420., 1e-9); ok(np.array_equal(v, v0) and law.n["broke"] > 1000, "(a) %d breakings and nothing else: not one speed changed" % law.n["broke"])
def stream(way, N=200000, u=100.):
    """1 per cent of the charge runs through the rest, which is at rest; K x density x 200 km/s x time x q = 1. short: rounds at odds 0.2, the stream drawn at new places each time. one: one single round, which the program cuts itself, among 256 neighbours that stay the same (DEPARTURES D4)"""
    g = np.random.default_rng(8); m = 1e9; rho = 1e6; L = (N * m / rho) ** (1 / 3); x = g.random((N, 3)) * L; v = np.zeros((N, 3)); S = np.arange(N // 100); v[S, 0] = u; calm = np.ones(N, bool); law = Law(seed=4, half=bool(MU)); n = 1 if way == "one" else 34; tot = 1 / Q; val = []
    for _ in range(n):
        x[S] = L * (.1 + .8 * g.random((len(S), 3))); r, nb = law.density(x, m, np.arange(N), 256 if way == "one" else 32); law.meet(x, v, calm, m, np.arange(N), np.full(N, rho), nb, tot / n / (law.kx * rho), None)
    return float(v[S, 0].mean() / u), law.n
for way in ("short", "one"): z, a = stream(way); ok(abs(z / math.exp(-.5) - 1) < .02, "(b) the drag, %s: the stream keeps %.4f of its speed, exp(-1/2) = %.4f (0.02); largest odds in a round %.3f, drawn over asked %.4f" % ("many short rounds" if way == "short" else "one long round cut into %d by the program" % a["cut"], z, math.exp(-.5), a["most"], a["drew"] / a["odds"]))
if not MU:
    a, b = (miss("canonical", o["q"], "group2") for o in (json.load(open(path("group2", "canonical", 21, "_gwp13"))), old("group2", "canonical", 21))); ok(abs(a - b) < .005, "(d) GWP13's law put back, stars equal to gas, canonical, start 21: miss %+.4f, LGR1 stored %+.4f (0.005)" % (a, b))
P("ALL PASS" if not BAD else "%d FAILED%s" % (len(BAD), ": refused, exit 1" if MU else "")); P("%.0f s" % (time.time() - t0)); P(END); open(OUT, "w").write("\n".join(LG) + "\n"); sys.exit(1 if BAD else 0)

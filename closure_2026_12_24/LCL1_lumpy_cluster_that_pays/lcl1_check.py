"""LCL1 known answers (FROZEN_CRITERIA.md section 5) and the sabotage.
  python3 -W ignore -B lcl1_check.py back      -> the two stored runs of answer 2 made again, into _external_data/lcl1
  python3 -W ignore -B lcl1_check.py           -> lcl1_check.out     python3 -W ignore -B lcl1_check.py MUTATE -> lcl1_MUTATE.out, exit 1
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from lcl1_lib import *
from math import erfc
if "back" in sys.argv:
    if not os.path.exists(BIG + "/back_control.json"):
        S, _ = Q4.start("xcop", 14, T4.finepart("xcop", 14, 0)); o = run(S, "xcop", "canonical", None); json.dump({a: b for a, b in o.items() if a[0] != "_"}, open(BIG + "/back_control.json", "w")); print("control done", o["sec"], flush=True)
    if not os.path.exists(BIG + "/back_group.json"):
        S, _ = Q4.start("group1", 21, U.blocks("group1", 21, 128, 0)["q"], n=128, L=O1.box("group1")); o = make(U.RAD, U.CELL)(S, "group1", "canonical", tau=0, pushon=True, eps=5., law=Law(), snap=[]); json.dump({a: b for a, b in o.items() if a[0] != "_"}, open(BIG + "/back_group.json", "w")); print("group done", o["sec"], flush=True)
    sys.exit()
MU = "MUTATE" in sys.argv; TAKE = 0. if MU else 1.; LG, BAD = [], []; t0 = time.time()
def P(s): print(s, flush=True); LG.append(s)
def ok(c, s): P(("PASS " if c else "FAIL ") + s); BAD.append(s) if not c else None
share = lambda x: erfc(x) + 2 * x * math.exp(-x * x) / math.sqrt(math.pi)
def gas(s, half=False, N=2000000, P0=.03, seed=3, **kw):
    """LGR1's gas at rest: N charges in a box, speeds s in each direction; those well inside may meet. nfix: all calm charge belongs to one halo of this calm mass"""
    g = np.random.default_rng(seed); m = 1e9; rho = 1e6; L = (N * m / rho) ** (1 / 3); x = g.random((N, 3)) * L; v = g.normal(size=(N, 3)) * s; calm = np.ones(N, bool); calm[g.permutation(N)[:N // 2]] = not half; law = Law(seed=seed, take=TAKE, **kw); law.pm = m; law.mark = calm.astype(np.int64) * (law.alpha > 0); law.cnt = np.bincount(law.mark, minlength=3); law.cnt[0] = 0
    at = np.flatnonzero(((x > .1 * L) & (x < .9 * L)).all(1) & calm); r, nb = law.density(x, m, at); v0 = v.copy(); b = law.meet(x, v, calm, m, at, r, nb, P0 / (law.kx * rho), lambda e: np.zeros(len(e))); return law, at, P0, v0, v, calm, b
if not MU:
    for s in (300., 420.):
        A = dict(soft=0, broke=0, at=0, warm=0.)
        for sd in range(3, 9):
            law, at, p, *_ = gas(s, seed=sd); A["at"] += len(at)
            for k in ("soft", "broke", "warm"): A[k] += law.n[k]
        al = A["soft"] + A["broke"]; ok(abs(A["broke"] / al - share(900 / (2 * s))) < .01, "1. no price, speeds %.0f km/s: share at w_b or faster %.4f, textbook %.4f (0.01)" % (s, A["broke"] / al, share(900 / (2 * s)))); ok(abs(2 * al / A["at"] / p - 1) < .03, "1. meetings per charge over the odds %.4f (0.03)" % (2 * al / A["at"] / p))
    law, *_ = gas(300., wb=1e9); w = law.n["warm"] / law.n["soft"] / 9e4; ok(abs(w / (1.5 * .15 * 1.85) - 1) < .03, "1. warmth per touch %.4f s^2, 1.5 q (2 - q) = %.4f (0.03)" % (w, 1.5 * .15 * 1.85))
for f in FT:
    c = 3 * math.sqrt(G * A0[f] * 1.2e12); two, one = 2 * math.sqrt(2 * c), 2 * math.sqrt(c); A = dict(soft=0, broke=0, held=0); lost = took = z = dp = 0.
    for sd in range(3, 9):
        law, at, p, v0, v, calm, b = gas(600., seed=sd, foot=f, alpha=3., nfix=1.2e12); a = law.n; lost += float(((v0 ** 2).sum() - (v ** 2).sum()) / 2); took += a["warm"] + a["paid"]; z = max(z, float(np.abs((v - v0).sum(0)).max() / np.abs(v0).sum())); dp = max(dp, a["dp"])
        for k in A: A[k] += a[k]
    r = A["broke"] / (A["soft"] + A["broke"]); t = share(two / 1200); ok(abs(r - t) < .01, "3. %s, all belong to 1.2e12 Msun: share that breaks %.4f, textbook %.4f with %.0f km/s (0.01); %d could not pay" % (f, r, t, two, A["held"]))
    ok(abs(lost / took - 1) < 1e-6, "3. %s: motion lost over warmth and price %.7f (1e-6)" % (f, lost / took)); ok(z < 1e-12 and dp < 1e-9, "3. %s: motion of the whole gas changed by %.1e of all motion (1e-12), of a pair by %.1e km/s" % (f, z, dp))
    if MU: continue
    A = dict(soft=0, broke=0, passed=0)
    for sd in range(3, 9):
        law, *_ = gas(600., True, seed=sd, foot=f, alpha=3., nfix=1.2e12)
        for k in A: A[k] += law.n[k]
    al = sum(A.values()); t = share(two / 1200) / 3 + share(one / 1200) * 2 / 3; ok(abs(A["broke"] / al - t) < .01, "3. %s, half the charge free: share that breaks %.4f, textbook %.4f with %.0f and %.0f km/s (0.01)" % (f, A["broke"] / al, t, one, two))
if not MU:
    for u in (1700., 1720.):
        n = 4000; x = np.random.default_rng(1).random((2 * n, 3)); v = np.zeros((2 * n, 3)); v[n:, 1] = u; calm = np.ones(2 * n, bool); law = Law(alpha=3., nfix=1.2e12); law.pm = 1.; law.mark = np.ones(2 * n, np.int64); law.cnt = np.array([0, 2 * n, 0]); law.once(x, v, calm, np.arange(n), np.ones(n), np.arange(n, 2 * n)[:, None], lambda e: np.zeros(len(e))); a = law.n; ok((a["broke"] == 0) == (u < 1712) and a["broke"] + a["held"] > 1900 and (a["held"] == 0) == (u > 1712), "4. pairs at %.0f km/s in a halo of 1.2e12 Msun: %d break, %d cannot pay" % (u, a["broke"], a["held"]))
    law, at, p, v0, v, calm, b = gas(600., alpha=1e6, nfix=1.2e12); ok(calm.all() and law.n["held"] > 1000, "6. alpha 1e6: nothing breaks, %d could not pay" % law.n["held"])
    # 5. the marks
    g = np.random.default_rng(11); pm = 8.4e9; mean = L3.RCOLD; ball = lambda n, R: (lambda e, r: e / np.linalg.norm(e, axis=1)[:, None] * r[:, None])(g.normal(size=(n, 3)), R * g.random(n) ** .8); a, b, c = 1500, 300, 60
    def scene(xa, xb, xc, va, vb, vc, law):
        no = [300, 60, 12]; X = np.concatenate([xa, xb, xc, sx, xa[:300], xb[:60], xc[:12]]); n = a + b + c + 3000; cold = np.r_[np.ones(n, bool), np.zeros(372, bool)]; V = np.concatenate([va + g.normal(size=(a, 3)) * 8, vb + g.normal(size=(b, 3)) * 5, vc + g.normal(size=(c, 3)) * 3, sv, np.zeros((372, 3))]); hp = np.where(np.arange(len(X))[:, None] < a + b + c, 1., 0.) * np.ones(3); law.belong(X, V, np.full(len(X), pm), cold.copy(), cold, cold, hp, None, mean, pm); return law.mark[:a], law.mark[a:a + b], law.mark[a + b:a + b + c], law.mark[a + b + c:]
    xa, xb, xc = ball(a, 350.), ball(b, 200.), ball(c, 100.); sx = (g.random((3000, 3)) - .5) * 3e4; sv = g.normal(size=(3000, 3)) * 300; e = np.array([1., 0, 0]); law = Law(alpha=3.); far = lambda m, k: np.bincount(m, minlength=k + 1)[k]
    ma, mb, mc, ms = scene(xa, xb + 3000 * e, xc - 4000 * e, -400 * e, 400 * e, 0 * e, law); A, B, C = (np.bincount(q).argmax() for q in (ma, mb, mc)); N = law.cnt * pm; ok(len({A, B, C}) == 3 and min(A, B, C) > 0 and all(abs(N[q] / (n * pm) - 1) < .05 for q, n in ((A, a), (B, b), (C, c))) and (ms > 0).sum() == 0, "5. two halos moving apart at 800 km/s and a small one: marks %d %d %d, N over what was laid %.3f %.3f %.3f (0.05), strangers marked %d" % (A, B, C, N[A] / a / pm, N[B] / b / pm, N[C] / c / pm, (ms > 0).sum()))
    ma, mb, mc, ms = scene(xa, xb + 3000 * e, xc + 150 * e, -400 * e, 400 * e, 300 * e, law); ok((mc == C).all() and far(ma, A) > .95 * a, "5. the small one inside the great one, passing at 700 km/s, keeps its own mark: %d of %d; the great one's %d of %d" % ((mc == C).sum(), c, far(ma, A), a))
    ma, mb, mc, ms = scene(xa, xb + 3000 * e, xc, -400 * e, 400 * e, -400 * e, law); ok((mc == A).mean() > .95, "5. at rest in the middle of the great one it takes the great one's: %d of %d" % ((mc == A).sum(), c))
    ma, mb, mc, ms = scene(xa, xb + 3000 * e, xc, -400 * e, 400 * e, -400 * e, law); ok(law.next < 9, "5. marks given out in all: %d" % (law.next - 1))
    try: z, s = json.load(open(BIG + "/back_control.json")), T4.get("xcop", "canonical", 0, 14, "_nopush"); p, q = Q4.ln(Q4.read(z, "canonical")["qd"].mean()), Q4.ln(s["qd"].mean()); ok(abs(p - q) < .02, "2. TCL4's control, X-COP like 14, made again: %+.4f, stored %+.4f (0.02)" % (p, q))
    except FileNotFoundError: ok(False, "2. TCL4's control: not run")
    try: z = json.load(open(BIG + "/back_group.json")); s = json.load(open(U.path("group1", "canonical", 21, "_mend"))); p, q = (O1.miss("canonical", o["q"], "group1") for o in (z, s)); ok(abs(p - q) < .005, "2. LGR2's mended run, gas alone, canonical, start 21, made again: miss %+.4f, stored %+.4f (0.005); same in every digit: %s" % (p, q, z["q"] == s["q"]))
    except FileNotFoundError: ok(False, "2. LGR2's run: not run")
P("ALL PASS" if not BAD else "%d FAILED%s" % (len(BAD), ": refused, exit 1" if MU else "")); P("%.0f s" % (time.time() - t0)); P(END); open(HERE + ("/lcl1_MUTATE.out" if MU else "/lcl1_check.out"), "w").write("\n".join(LG) + "\n"); sys.exit(1 if BAD else 0)

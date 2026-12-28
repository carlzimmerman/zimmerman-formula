"""LTS1's known answers that need no long run: 3 (forces against the slope of the energy; books of healing and of paid breaks), 4 (who meets whom, how fast, against drawn numbers), and the rules of GRH6 one by one.   python3 -W ignore -B lts1_check.py"""
import sys; sys.dont_write_bytecode = True
from lts1 import *; from lts1 import _
LG = []
def say(ok, s): LG.append(("PASS " if ok else "FAIL ") + s); print(LG[-1], flush=True); return ok
def note(s): LG.append("     " + s); print(LG[-1], flush=True)
x, v, m, NS = begin("1e11", 80000); r = nrm3(x); n = len(m); T = Town("P"); S = Law(); Xc = np.array([500., 0, 0]); f = lambda a, w: np.exp(-(r / w) ** 2)[:, None] * a
WAYS = dict(breathe=f(x, 60.), squeeze=f(x * [1., 1., -2.], 60.), shear=f(x[:, [1, 0, 2]] * [1., 0., 0.], 60.), shift=f(np.array([1., 0, 0]) * 30, 80.), edge=np.exp(-((r - 120) / 25) ** 2)[:, None] * x); STEP = 2e-5
WAYS = {k: np.where((r > .35)[:, None], w, 0.) for k, w in WAYS.items()}      # inside the innermost shell (0.3 kpc) the program lets every force fall to zero on purpose; those few bits stay where they are
q_ = np.r_[0., np.geomspace(1e-3, 1e2, 3000000)]; e_ = Epush(q_); S._t = q_, np.r_[0., np.cumsum(.5 * (e_[1:] + e_[:-1]) * np.diff(q_))]      # a finer table of the energy than the runs keep: the push is steep where the pull of calm charge comes near a0
def slope(kd, town, way, form="Q", e=STEP, one_=None):
    """work of the push along a way, and the fall of F"""
    z = kd > 0 if one_ is None else kd == one_; y = np.where(z[:, None], WAYS[way], 0.); a = S.force(x, m, kd, form, town, Xc if town else None) - S.force(x, m, 0 * kd, form, None, None); w = float((m[:, None] * a * y).sum()); W = []
    for s in (1, -1): S.force(x + s * e * y, m, kd, "Q", town, Xc if town else None, energy=True); W.append(S.W)
    return w, -(W[0] - W[1]) / (2 * e), float((m[:, None] * np.abs(a * y)).sum())
one_ = np.zeros(n, np.int64); one_[NS:] = 1; two_ = one_.copy(); two_[NS::2] = 2
for nm, kd, town in (("galaxy alone", one_, None), ("galaxy with the cluster's loose charge at 500 kpc", one_, T)):
    q = {w: slope(kd, town, w) for w in WAYS}; bad = max(abs(a - b) / c for a, b, c in q.values()); say(bad < 1e-3, "3. force of push and wall against the slope of F, %s: worst of %d ways %.1e of the work (line 1e-3)" % (nm, len(q), bad)); note("%d bits inside 0.35 kpc left out; " % (r[NS:] < .35).sum() + ", ".join("%s %.1e" % (w, abs(a - b) / c) for w, (a, b, c) in q.items()))
# two kinds: what the galaxy's settled charge does to F2 is known apart, so only the part that the shells add is asked
q = {}
for w in WAYS:
    y = np.where((two_ == 2)[:, None], WAYS[w], 0.); k = two_ == 2; a = S.force(x, m, two_, "Q", T, Xc) - S.force(x, m, 0 * two_, "Q", None, None); W = []; Wn = []
    for s in (1, -1): S.force(x + s * STEP * y, m, two_, "Q", T, Xc, energy=True); W.append(S.W); X = x[k] + s * STEP * y[k] + Xc; Y = np.interp(nrm3(X), T.r, tail(T.r, T.F2)); Wn.append(float((m[k] * Y).sum()))
    lin = []
    for s in (1, -1):      # the straight part, a0 P0 V summed over the shells, taken out of W and put back exactly by Wn
        c = S.split(x + s * STEP * y, m, two_); f2, d2 = S.pot(c[2]); V = S.grad(f2, d2); X = S.grid + Xc; S0, L0 = T.vec(X, T.ds), T.vec(X, T.dl); P0 = along(S0 + L0, Epush) - along(S0, wall); lin.append(A ** 2 / (4 * math.pi * G) * float((((P0 * V).sum(-1) * S.w).sum(1) * S.r ** 3).sum() * S.dl))
    F = -((W[0] - lin[0] + Wn[0]) - (W[1] - lin[1] + Wn[1])) / (2 * STEP); q[w] = (float((m[:, None] * a * y).sum()), F, float((m[:, None] * np.abs(a * y)).sum()))
bad = max(abs(a - b) / c for a, b, c in q.values()); say(bad < 3e-3, "3. the same for charge that has gone over to the cluster: worst %.1e (line 3e-3, since the cluster's own middle lies between the shells)" % bad); note(", ".join("%s %.1e" % (w, abs(a - b) / c) for w, (a, b, c) in q.items()))
# meetings one by one: pairs with drawn speeds, heights, states
g = np.random.default_rng(5); N = 400000; h = N // 2; ord_ = np.arange(h).astype(np.int64)
def pairs(sa, sb, w, H=(0, 0), Hc=(1e30, 1e30), rest=(0, 0), **r_):
    o = {**RULES, **r_}; op = np.array([o[k] for k in "wb q lam heal pay old over".split()], float); V = np.zeros((N, 3)); d = g.normal(size=(h, 3)); d *= (w / nrm3(d))[:, None]; u = g.normal(size=(h, 3)) * 200; V[:h] = u + d / 2; V[h:] = u - d / 2; st = np.r_[np.full(h, sa), np.full(h, sb)].astype(np.int64); nb = np.repeat(np.arange(h, N), 1).reshape(h, 1); nb = np.concatenate([nb, np.arange(h).reshape(h, 1)]).astype(np.int64); f = lambda a: np.r_[np.full(h, a[0]), np.full(h, a[1])].astype(float); V0 = V.copy(); c = np.zeros(24)
    _.own(N_(h), P_(ord_), I_(1), P_(nb), P_(np.full(N, 2.)), P_(V), P_(st), P_(f(rest)), P_(f(rest)), P_(f(H)), P_(f(Hc)), P_(f((1e5, 1e5))), P_(f((1e5, 1e5))), P_(op), P_(c)); w1 = nrm3(V[:h] - V[h:]); return dict(st=st, w1=w1, c=c, mom=np.abs(V[:h] + V[h:] - V0[:h] - V0[h:]).max(), a=st[:h], b=st[h:])
w = g.uniform(1, 2000, h); E0 = w ** 2 / 4; ok = []
z = pairs(1, 0, w, H=(-1e5, -1e5)); s = w < 375; ok.append((s == (z["b"] == 1)).all() and np.allclose(z["w1"][s], .85 * w[s]) and np.allclose(z["w1"][~s], w[~s]) and z["mom"] < 1e-9); note("T1, T3: broken heals below 375 km/s at no cost where the place lies low, keeps 0.85 of its speed: %s" % ok[-1])
z = pairs(1, 0, w, H=(1e4, 1e4)); s = (w < 375) & (.7225 * E0 >= 1e4); bk = np.abs((z["w1"] ** 2 / 4 + 1e4 - .7225 * E0)[s]).max() / 1e4; ok.append((s == (z["b"] == 1)).all() and bk < 1e-3 and np.allclose(z["w1"][~s], w[~s])); note("T3: where the place lies 1e4 (km/s)^2 high the pair pays it or nothing happens; books to %.0e: %s" % (bk, ok[-1]))
z = pairs(1, 1, w, H=(-1e5, -5e4)); s = (w >= 750) & (E0 >= 1.5e5); t = w < 750; bk = np.abs((z["w1"] ** 2 / 4 + 1.5e5 - E0)[s]).max() / 1.5e5; ok.append((s == (z["a"] == 0)).all() and (s == (z["b"] == 0)).all() and bk < 1e-3 and np.allclose(z["w1"][t], .85 * w[t]) and np.allclose(z["w1"][~s & ~t], w[~s & ~t])); note("B1, B2: both break from 775 km/s, when they can pay both heights; books to %.0e: %s" % (bk, ok[-1]))
z = pairs(1, 1, w, H=(-1e5, -5e4), rest=(1, 0)); s = w >= 750; ok.append((z["a"] == 1).all() and (s == (z["b"] == 0)).all()); note("B1: one at rest does not break, the other pays for itself alone: %s" % ok[-1])
z = pairs(0, 0, w); ok.append(np.allclose(z["w1"], w)); z = pairs(1, 1, w, lam=.2); s = (w < 750) & (w ** 2 >= .2e5); ok.append(np.allclose(z["w1"][s], .85 * w[s]) and np.allclose(z["w1"][~s & (w < 750)], w[~s & (w < 750)])); note("N2, and the speed limit w^2 < 0.2 y: %s %s" % (ok[-2], ok[-1]))
z = pairs(1, 2, w, H=(-1e5, -1e5), Hc=(-1e6, -1e6)); s = w < 750; ok.append((s == (z["a"] == 2)).all() and (z["b"] == 2).all()); z = pairs(1, 2, w, H=(-1e5, -1e5), Hc=(-1e6, -1e6), rest=(1, 0)); ok.append((z["a"][s] == 1).all() and np.allclose(z["w1"][s], w[s])); z = pairs(1, 2, w, H=(-1e5, -1e5), Hc=(1e5, 1e5)); ok.append((s == (z["b"] == 1)).all()); z = pairs(1, 2, w, H=(-1e5, -1e5), Hc=(-1e6, -1e6), over=0); ok.append((z["a"][s] == 1).all()); note("T4 and N4: over to the deeper halo when both move, not when one rests, back when the galaxy's lies lower, never with the rule off: %s %s %s %s" % tuple(ok[-4:]))
say(all(ok), "3. healing, paid breaks and every line of GRH6's section 3 that is used, on 200,000 pairs each")
# 4: who meets the cluster's charge, how often and how fast
r0, V0 = 500., np.array([0, 1220., 0]); sg, rho, lo, se, vc = (float(np.interp(r0, T.r, q)) for q in (T.sig, T.rho, T.lo, T.se, T.v)); N = 2000000; od = 1 - math.exp(-KX * rho * .004); f = lambda a: np.full(N, float(a)); st = np.ones(N, np.int64); V = np.tile(V0, (N, 1)); c = np.zeros(24); o = {**RULES, "pay": 0, "over": 0}; op = np.array([o[k] for k in "wb q lam heal pay old over".split()], float); k_ = 40.
_.sea(N_(N), P_(f(od * k_)), P_(V), P_(st), P_(f(0)), P_(f(0)), P_(f(0)), P_(f(1e30)), P_(f(0)), P_(f(0)), P_(f(lo)), P_(f(se)), P_(f(.18)), P_(f(sg)), P_(f(vc / 6)), P_(f(0)), D_(1.), D_(1.25), D_(1.), P_(op), P_(c))
u = g.normal(size=(4000000, 3)); q1 = float((nrm3(V0 - u * sg * 1.25) >= 750).mean()); q2 = float((nrm3(V0 - u * sg) >= 750).mean()); want = N * od * k_ * np.array([1., lo * q1, se * q2, .18 * q2]); got = np.array([c[11], c[16], c[17], c[18]]); dev = np.abs(got / want - 1); say(dev.max() < .03 + 3 / math.sqrt(want.min()), "4. hits by the cluster's charge at 500 kpc, and those at 750 km/s or more by loose, settled, other galaxies' charge, against drawn numbers: worst %.3f (line 0.03 and noise)" % dev.max()); note("one bit is hit %.2f times in a billion years; share at 750 or more: loose %.2f, settled %.2f; random speed one way %.0f km/s" % (od / .004, q1, q2, sg))
open(ME + "/lts1_check.out", "w").write("\n".join(LG) + "\n" + END + "\n"); print("ALL PASS" if all(not l.startswith("FAIL") for l in LG) else "NOT ALL PASS")

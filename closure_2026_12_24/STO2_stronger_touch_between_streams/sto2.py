"""STO2, the vote (FROZEN_CRITERIA.md section 2): only streams touch, q 0.45. STO1's library, GWP14's grades and words, read only.
  python3 -W ignore -B sto2.py check | run N third|main|rows [canonical alt] | grade      Runs lie in _external_data/sto2. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import json, time, glob, shutil; from concurrent.futures import ProcessPoolExecutor, as_completed
from sto1_path import *; import gwp14 as V; HERE = os.path.dirname(os.path.abspath(__file__)); BIG2 = T.ROOT + "/_external_data/sto2"; [os.makedirs(BIG2 + x, exist_ok=True) for x in ("/cl", "/gal", "/logs")]; V.BIG = BIG2; LG = []; END = "STO2; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"
OLD3, EE, KD, GR, MM = V.OLD3, V.EE, V.KD, V.GR, (3e11, 1e11, 1e10, 1e9); FEW = {M: (3, 4, 5, 8) if M == 1e9 else (3, 6, 9, 10) for M in MM}; K_ = 500.
ROW = dict(main={}, seed=dict(seed=2), fine=dict(bins=2., half=1), qlo=dict(q=.3), qhi=dict(q=.6), slow=dict(wb=800.), fast=dict(wb=1000.), low=dict(still=1 / 12), high=dict(still=1 / 3))
NAME = dict(seed="another seed", fine="places, nodes and steps half as wide", qlo="q 0.3", qhi="q 0.6", slow="w_b 800 km/s", fast="w_b 1000 km/s", low="at rest = a twelfth of the round speed", high="at rest = a third of the round speed")
def job(a):
    p = V.path(a); t = time.time()
    if os.path.exists(p): return a, 0.
    kind, f, x, i, r = a; o = dict(ROW[r]); q = o.pop("q", .45); half = o.pop("half", 0); o.update(k=K_ * q, graze=q); z = galaxy(f, x, i, **({"nodes": 2.5} if half else {}), **o) if kind == "g" else cluster(x, f, i, **({"nodes": 1.5} if half else {}), **o)
    z["sec"] = time.time() - t; json.dump(z, open(p + ".tmp%d" % os.getpid(), "w")); os.replace(p + ".tmp%d" % os.getpid(), p); return a, time.time() - t
def jobs(md, f):
    c = lambda E, k, r="main": [("c", f, x, e, r) for e in E for x in k]; g = lambda M, H, r="main": [("g", f, M, i, r) for i in H]
    if md == "third": return g(3e11, (6, 9)) + c((.4, .25), KD) + c((.4, .25), GR) + g(3e11, (3, 10)) + c((.6,), KD) + g(1e9, FEW[1e9]) + g(1e11, FEW[1e11]) + g(1e10, FEW[1e10])
    if md == "main": return c(EE, KD + GR) + [a for M in MM for a in g(M, range(12))]
    return [a for r in NAME for a in g(3e11, FEW[3e11], r) + c(OLD3, KD, r) + c((.4, .25), GR, r)]
def P_(s=""): print(s, flush=True); LG.append(s)
FF = lambda v: " ".join("%+.2f" % x for x in v); have = lambda J: all(os.path.exists(V.path(a)) for a in J)
def third(f, big, r="main", MS=MM):
    """STO1's rule on STO1's set: three of four per mass; clusters at 0.4, 0.25, 0.6; groups at 0.4, 0.25"""
    V.BIG = big; q = {M: {i: V.ld("g", f, M, i, r) for i in FEW[M]} for M in MS}; n = {M: (sum(a["on"] for a in y.values()), 0, 4) for M, y in q.items()}; w = V.fits(f, r, OLD3); gm = [[V.GG.miss(f, V.ld("c", f, k, e, r)["q"], st) for st, k in ((1, "group1"), (2, "group2"))] for e in (.4, .25)]; V.BIG = BIG2; return w, gm, q, n
def tell(tag, w, gm, q, n, E, EG):
    P_("  %-22s galaxies on the law: %s" % (tag, "; ".join("%.0e %d of %d (worst %s; at R %s)" % (M, n[M][0], n[M][2], FF([a["worst"] for a in q[M].values()]), FF([a["d"][-1] for a in q[M].values()])) for M in q)))
    P_("  %-22s clusters %s: C at 100 | 300 kpc at %s: %s | %s; groups at %s: %s" % ("", w[0], " ".join("%g" % e for e in E), FF([w[1][e, 100.][0] for e in E]), FF([w[1][e, 300.][0] for e in E]), " ".join("%g" % e for e in EG), "; ".join("%+.2f to %+.2f %s" % (min(a), max(a), "agree" if V.agree(a) else "miss") for a in gm)))
if __name__ == "__main__":
    md = sys.argv[1]; FO = [f for f in ("canonical", "alt") if f in sys.argv[2:]] or ["canonical", "alt"]
    if md == "check":
        x = NEW[1]; bad = 0
        def gas(s, stream, odds, steps, seed, n=4000, k=100., q=.45):
            g = np.random.default_rng(seed); b = int(math.log(100 / .02) / math.log(1.1)); lo, hi = .02 * 1.1 ** b, .02 * 1.1 ** (b + 1); R = g.uniform(lo ** 3, hi ** 3, n) ** (1 / 3); m = np.full(n, 1e7); vol = 4 / 3 * math.pi * (hi ** 3 - lo ** 3); v = g.normal(0, s, n); l2 = R * R * s * s * -2 * np.log(1 - g.random(n)); fa = np.arange(n) % 10 == 0
            if stream: v, l2 = np.where(fa, stream, 0.), np.zeros(n)
            cf, Y = np.ones(n), np.zeros(n); law(x, dict(k=k, wb=1e9, graze=q, still=0.)); x.books_reset(C.c_ulonglong(seed)); p = lambda z: z.ctypes.data_as(C.POINTER(C.c_double)); x.box.argtypes = [C.c_int] + [C.POINTER(C.c_double)] * 6 + [C.c_double, C.c_long]; x.box.restype = None
            x.box(n, p(R), p(v), p(l2), p(m), p(cf), p(Y), odds / (k * CM2G * 200 * m.sum() / vol) / steps, steps); return num(x, "NSOFT"), num(x, "HEAT"), (v[fa].mean() - v[~fa].mean()) / stream if stream else 0.
        z = np.array([gas(150., 0., .03, 1, i) for i in range(200)]).sum(0); w = z[1] / z[0] / (1.5 * 150 ** 2 * .45 * 1.55); u = np.mean([gas(0., 250., 1., 50, i)[2] for i in range(40)])
        for c, s in ((abs(w - 1) < .03, "warmth per touch of a gas at rest over 1.5 s^2 q (2 - q), q 0.45: %.4f (within 0.03)" % w), (abs(u / math.exp(-.5) - 1) < .02, "a cold stream through cold charge, k x density x 200 km/s x time = 1: speed left %.4f, exp(-1/2) = %.4f (within 0.02)" % (u, math.exp(-.5))), ("ALL PASS" in open(HERE + "/../STO1_only_streams_touch/sto1_check.out").read(), "STO1's known answers stand")): bad += not c; P_(("PASS " if c else "FAIL ") + s)
        P_("ALL PASS" if not bad else "%d FAILED" % bad); open(HERE + "/sto2_check.out", "w").write("\n".join(LG + [END]) + "\n"); sys.exit(bad)
    if md == "run":
        assert "ALL PASS" in open(HERE + "/sto2_check.out").read(); J = [a for z in zip(*[jobs(sys.argv[3], f) for f in FO]) for a in z if not os.path.exists(V.path(a))]; t = time.time(); n = 0
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            for z in as_completed([ex.submit(job, a) for a in J]): n += 1; a, s = z.result(); o = V.ld(*a); print("%3d of %d, %5.0f s | %-30s %4.0f s  %s" % (n, len(J), time.time() - t, " ".join(("%g" % x if isinstance(x, float) else str(x)) for x in a[1:]), s, ("on " if o["on"] else "OFF") + " worst %+.3f at %.0f of %.0f kpc" % (o["worst"], o["at"], o["R"]) if a[0] == "g" else "K/law at 100, 200, 300, 500 kpc " + " ".join("%.2f" % o["q"][j] for j in (1, 3, 4, 5))), flush=True)
        print("done"); sys.exit()
    OUT = {}; known = "ALL PASS" in open(HERE + "/sto2_check.out").read(); S2 = lambda v: V.say(v)
    for f in FO:
        P_("\n%s: only streams touch; K 500 cm^2/g at 200 km/s, q 0.45, w_b 900 km/s" % f)
        for p in glob.glob(BIG14 + "/cl/%s_*_ordinary.json" % f): d = BIG2 + "/cl/" + os.path.basename(p); os.path.exists(d) or shutil.copy(p, d)
        if not have(jobs("third", f)): J = [a for a in jobs("third", f) if os.path.exists(V.path(a))]; P_("  a third of the vote: %d of %d runs in" % (len(J), len(jobs("third", f)))); continue
        o = third(f, BIG14); tell("GWP14's law, a third", *o, OLD3, (.4, .25)); P_("  %-22s -> %s" % ("", S2(V.word(o[0], o[1], o[3])))); o = third(f, BIG2); tell("this law, a third", *o, OLD3, (.4, .25)); v3 = V.word(o[0], o[1], o[3]); P_("  A THIRD OF THE VOTE %s: %s%s" % (f, S2(v3) if known else "NOT EVALUABLE", ", one program")); OUT[f] = dict(third=S2(v3))
        P_("  still streaming, between 0.05, 0.1, 0.2, 0.35, 0.6 and 1 of R, mean of the four: %s" % "; ".join("%.0e %s" % (M, " ".join("%.2f" % x for x in np.mean([a["moving"] for a in o[2][M].values()], axis=0))) for M in MM))
        fr = []; base = V.word(o[0], o[1], {3e11: o[3][3e11]})
        for r in NAME:
            if not have([a for a in jobs("rows", f) if a[-1] == r]): continue
            z = third(f, BIG2, r, (3e11,)); v = V.word(z[0], z[1], z[3]); turn = V.core(v) != V.core(base); fr += [NAME[r]] * turn; tell(NAME[r][:22], *z, OLD3, (.4, .25)); P_("  %-22s -> %s: %s" % ("", S2(v), "TURNS IT" if turn else "stands"))
        if have(jobs("main", f)):
            w, gm, q, n = V.look(f); v = V.word(w, gm, n); tell("THE FULL VOTE", w, gm, q, n, EE, EE); m = [abs(a["worst"]) for a in q[3e11].values()]; m0 = [abs(json.load(open(BIG14 + "/gal/%s_3e+11_%d_main.json" % (f, i)))["worst"]) for i in range(12)]; room = n[3e11][0] == 12 and np.median(m) <= .06
            P_("  WORD %s: %s%s, one program; %s (3e11 Msun: %d of 12, middle worst miss %.3f, largest %.3f; GWP14 %.3f and %.3f)" % (f, S2(v) if known else "NOT EVALUABLE", ", FRAGILE (%s)" % "; ".join(fr) if fr else "", "WITH ROOM" if room else "not with room", n[3e11][0], np.median(m), max(m), np.median(m0), max(m0))); OUT[f].update(word=S2(v), fragile=fr, room=bool(room))
    P_("\n" + END); open(HERE + "/sto2_grade.out", "w").write("\n".join(LG) + "\n"); json.dump(OUT, open(HERE + "/sto2_grade.json", "w"), indent=0)

"""STO1, the vote (FROZEN_CRITERIA.md section 2).
  python3 -W ignore -B sto1.py run N [canonical alt]     python3 -W ignore -B sto1.py grade -> sto1_grade.out / .json
Runs lie in _external_data/sto1. Grades, lines and the word are GWP14's own functions. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import json, time; from concurrent.futures import ProcessPoolExecutor, as_completed
from sto1_lib import *; import gwp14 as V; HERE = os.path.dirname(os.path.abspath(__file__)); FEW, SMALL = (3, 6, 9, 10), (3, 4, 5, 8); MM = (3e11, 1e11, 1e10, 1e9); H = {M: SMALL if M == 1e9 else FEW for M in MM}; LG = []
ROW = dict(main={}, low=dict(still=1 / 12), high=dict(still=1 / 3), off=dict(touch=0.)); NAME = dict(low="at rest = a twelfth of the round speed", high="at rest = a third of the round speed", off="SABOTAGE, no touch at all")
def path(a, big=BIG): return big + ("/cl/" if a[0] == "c" else "/gal/") + "_".join(("%g" % x if isinstance(x, float) else str(x)) for x in a[1:]) + ".json"
def job(a):
    p = path(a); t = time.time()
    if os.path.exists(p): return a, 0.
    kind, f, x, i, r = a; z = galaxy(f, x, i, **ROW[r]) if kind == "g" else cluster(x, f, i, **ROW[r]); z["sec"] = time.time() - t; json.dump(z, open(p + ".tmp", "w")); os.replace(p + ".tmp", p); return a, time.time() - t
def jobs(f):
    g = lambda M, r="main": [("g", f, M, i, r) for i in H[M]]; c = [("c", f, k, e, "main") for e in (.4, .25, .6) for k in ("xcop", "clash")] + [("c", f, k, e, "main") for e in (.4, .25) for k in ("group1", "group2")]
    return g(3e11) + g(1e9) + c + g(1e11) + g(1e10) + [a for r in ("low", "high", "off") for M in (3e11, 1e9) for a in g(M, r)]
def look(f, big, r="main", MS=MM):
    V.BIG = big; q = {M: {i: V.ld("g", f, M, i, r) for i in H[M]} for M in MS}; n = {M: (sum(a["on"] for a in y.values()), 0, 4) for M, y in q.items()}
    if r != "main": r = "main"  # rows run galaxies only; clusters and groups stand as in the main runs
    return V.fits(f, r, (.4, .25, .6)), [[V.GG.miss(f, V.ld("c", f, k, e, r)["q"], st) for st, k in ((1, "group1"), (2, "group2"))] for e in (.4, .25)], q, n
P_ = lambda s="": (print(s, flush=True), LG.append(s))
if __name__ == "__main__":
    FO = [f for f in ("canonical", "alt") if f in sys.argv[2:]] or ["canonical", "alt"]
    if sys.argv[1] == "run":
        assert "ALL PASS" in open(HERE + "/sto1_check.out").read(); J = [a for z in zip(*[jobs(f) for f in FO]) for a in z if not os.path.exists(path(a))]; t = time.time(); n = 0
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            for z in as_completed([ex.submit(job, a) for a in J]): n += 1; a, s = z.result(); o = json.load(open(path(a))); print("%3d of %d, %5.0f s | %-30s %4.0f s  %s" % (n, len(J), time.time() - t, " ".join(("%g" % x if isinstance(x, float) else str(x)) for x in a[1:]), s, ("on " if o["on"] else "OFF") + " worst %+.3f at %.0f of %.0f kpc" % (o["worst"], o["at"], o["R"]) if a[0] == "g" else "K/law at 100, 200, 300, 500 kpc " + " ".join("%.2f" % o["q"][j] for j in (1, 3, 4, 5))), flush=True)
        print("done"); sys.exit()
    OUT = {}; known = "ALL PASS" in open(HERE + "/sto1_check.out").read(); FF = lambda v: " ".join("%+.2f" % x for x in v)
    for f in FO:
        P_("\n%s: K 500 cm^2/g at 200 km/s, q 0.15, w_b 900 km/s, unchanged; a touch needs two streams, at rest = slower than a sixth of the round speed" % f); W = {}
        for tag, big in (("GWP14's law, the same runs", BIG14), ("only streams touch", BIG)):
            w, gm, q, n = look(f, big); v = V.word(w, gm, n); W[tag] = v
            P_("  %-26s galaxies on the law, of 4: %s" % (tag, "; ".join("%.0e %d (worst %s; at R %s)" % (M, n[M][0], FF([a["worst"] for a in q[M].values()]), FF([a["d"][-1] for a in q[M].values()])) for M in MM)))
            P_("  %-26s clusters %s: C at 100 | 300 kpc, histories 0.4 0.25 0.6: %s | %s; groups at 0.4 and 0.25: %s" % ("", w[0], FF([w[1][e, 100.][0] for e in (.4, .25, .6)]), FF([w[1][e, 300.][0] for e in (.4, .25, .6)]), "; ".join("%+.3f to %+.3f %s" % (min(a), max(a), "agree" if V.agree(a) else "miss") for a in gm)))
            P_("  %-26s -> %s" % ("", V.say(v).replace("ONE LAW CARRIES ALL THREE SIZES", "ONLY STREAMS NEED TOUCH" if big == BIG else "ONE LAW CARRIES ALL THREE SIZES")))
        base = q; b0 = V.word(w, gm, {M: n[M] for M in (3e11, 1e9)}); fr = []; P_("  still streaming, between 0.05, 0.1, 0.2, 0.35, 0.6 and 1 of R, mean of the four: %s" % "; ".join("%.0e %s" % (M, " ".join("%.2f" % x for x in np.mean([a["moving"] for a in q[M].values()], axis=0))) for M in MM))
        for r in ("low", "high", "off"):
            if not all(os.path.exists(path(("g", f, M, i, r))) for M in (3e11, 1e9) for i in H[M]): P_("  %-40s not run" % NAME[r]); continue
            w2, g2, q2, n2 = look(f, BIG, r, (3e11, 1e9)); v2 = V.word(w2, g2, n2); turn = V.core(v2) != V.core(b0)
            if r == "off": good = not v2[0].startswith("ONE LAW"); known = known and good
            else: fr += [NAME[r]] * turn
            P_("  %-40s %s -> %s" % (NAME[r], "; ".join("%.0e %d of 4 (worst %s)" % (M, n2[M][0], FF([a["worst"] for a in q2[M].values()])) for M in (3e11, 1e9)), ("refused" if good else "NOT REFUSED") if r == "off" else "TURNS IT" if turn else "stands"))
        word = "NOT EVALUABLE" if not known else V.say(v).replace("ONE LAW CARRIES ALL THREE SIZES", "ONLY STREAMS NEED TOUCH"); OUT[f] = dict(word=word, fragile=fr, gwp14=V.say(W["GWP14's law, the same runs"])); P_("  WORD %s: %s%s, one program; a third of GWP14's vote" % (f, word, ", FRAGILE (%s)" % "; ".join(fr) if fr else ""))
    P_("\n" + END); open(HERE + "/sto1_grade.out", "w").write("\n".join(LG) + "\n"); json.dump(OUT, open(HERE + "/sto1_grade.json", "w"), indent=0)

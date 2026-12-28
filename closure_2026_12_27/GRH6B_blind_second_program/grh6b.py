"""GRH6B: the runs and the grade.  nice -n 10 python3 -W ignore -B grh6b.py pre|vote N   |   grade -> grh6b_grade.out / .json
One small file per run in _external_data/grh6b; a run whose file is there is not made again. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import json, time
from concurrent.futures import ProcessPoolExecutor, as_completed
from grh6b_lib import *
import gwp_grid as G
HERE = os.path.dirname(os.path.abspath(__file__)); MG = (1e9, 1e10, 1e11, 3e11); MW = 6.6e10; H3 = (.4, .25, .6); KD = ("xcop", "clash"); GR = ("group1", "group2"); HM = (0, 3, 6, 9); TM = (3.3, 5.9); XM = (.5, .15)
PRE = dict(main={}, cosine=dict(cosine=True), gone=dict(gone=1), outer=dict(nout=600), inner=dict(nin=2400), fine=dict(nodes=2.5, bins=2.), seed2=dict(seed=2), big10=dict(big=10., nout=240))
path = lambda a: BIG + dict(g="/gal/", c="/cl/", m="/mer/", p="/pre/")[a[0]] + "_".join("%g" % x if isinstance(x, float) else str(x) for x in a[1:]) + ".json"
def jobs(md):
    if md == "pre": return [("p", f, 1e11, i, r) for r in PRE for i in (0, 9) for f in FTS]
    return [("g", f, M, i) for M in MG for i in range(12) for f in FTS] + [("g", f, MW, i) for i in range(12) for f in FTS] + [("c", f, k, e) for K in (KD, GR) for e in H3 if K == KD or e != .6 for k in K for f in FTS] + [("m", f, M, i, t, x, c) for M in (3e11, 1e11) for x in XM for t in TM for i in HM for c in ("merger", "control") for f in FTS]
def job(a):
    p = path(a); t = time.time()
    if not os.path.exists(p):
        z = galaxy(a[1], a[2], a[3], **PRE[a[4]]) if a[0] == "p" else galaxy(a[1], a[2], a[3]) if a[0] == "g" else cluster(a[2], a[1], a[3]) if a[0] == "c" else galaxy(a[1], a[2], a[3], merger=(a[4], a[5]), control=a[6] == "control")
        z["sec"] = time.time() - t; json.dump(z, open(p + ".tmp", "w"), default=float); os.replace(p + ".tmp", p)
    return a, time.time() - t
ld = lambda *a: json.load(open(path(a))); have = lambda J: all(os.path.exists(path(a)) for a in J); worst = lambda q: max(q, key=lambda z: abs(z["worst"]))
if __name__ == "__main__":
    md = sys.argv[1]; known = os.path.exists(HERE + "/grh6b_check.out") and "ALL PASS" in open(HERE + "/grh6b_check.out").read()
    if md != "grade":
        assert md == "pre" or known; J = [a for a in jobs(md) if not os.path.exists(path(a))]; t = time.time()
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            for n, z in enumerate(as_completed([ex.submit(job, a) for a in J])): print("%d of %d, %.0f s: %s, %.0f s" % (n + 1, len(J), time.time() - t, z.result()[0], z.result()[1]), flush=True)
        print("done"); sys.exit()
    LG = []; OUT = {}
    def P_(s): print(s); LG.append(s)
    for f in FTS:
        P_("\n[%s] known answers %s" % (f, "ALL PASS" if known else "NOT PASSED")); O = OUT[f] = {}; miss = []; run = []; todo = []
        for M in MG:
            if not have([("g", f, M, i) for i in range(12)]): todo.append("part 1, %g" % M); continue
            q = [ld("g", f, M, i) for i in range(12)]; n, n6 = sum(z["on"] for z in q), sum(z["on"] for z in q[:6]); w = worst(q); h = n >= 10 and n6 >= 5; O["1 %g" % M] = dict(on=n, on6=n6, holds=h, worst=[z["worst"] for z in q]); miss += ["1: %g Msun" % M] * (not h); run += [("galaxy", M, i, z["broken"]) for i, z in enumerate(q)]
            P_("  part 1, %.0e Msun: %d of 12 on the law, %d of histories 0 to 5: %s; worst miss %+.3f dex at %.0f of %.0f kpc (history %d); by history %s; broken share at most %.4f" % (M, n, n6, "HOLDS" if h else "MISSES", w["worst"], w["at"], w["R"], q.index(w), " ".join("%+.3f" % z["worst"] for z in q), max(z["broken"] for z in q)))
        if have([("g", f, MW, i) for i in range(12)]):
            q = [ld("g", f, MW, i) for i in range(12)]; top = [max(z["share"][:7]) for z in q]; n, on = sum(x <= .10 for x in top), sum(z["on"] for z in q); h = n >= 10 and on >= 10; O["4"] = dict(spared=n, on=on, holds=h, top=top); miss += ["4: push on satellites"] * (not h); run += [("galaxy", MW, i, z["broken"]) for i, z in enumerate(q)]
            P_("  part 4, 6.6e10 Msun: share of the push 0.10 or less in %d of 12, on the law %d of 12 (worst %+.3f): %s; largest share %.4f, by history %s; largest at 20 30 45 60 80 100 kpc and R: %s" % (n, on, worst(q)["worst"], "HOLDS" if h else "MISSES", max(top), " ".join("%.3f" % x for x in top), " ".join("%.3f" % max(z["share"][j] for z in q) for j in range(7))))
        else: todo.append("part 4")
        if have([("c", f, k, e) for k in KD for e in H3]):
            w = G.word(f, lambda k, e: ld("c", f, k, e)); h = w[0] == "FITS"; O["2"] = dict(word=w[0], C100=w[1], C300=w[2], holds=h); miss += ["2: clusters " + w[0]] * (not h); P_("  part 2, clusters at 0.4, 0.25, 0.6: %s; C in errors (minus: too heavy) at 100 kpc %s, at 300 kpc %s; at 0.4 each way of weighing alone %+.2f %+.2f; all runs to their end %s" % (w[0], " ".join("%+.2f" % x for x in w[1]), " ".join("%+.2f" % x for x in w[2]), w[3][1], w[3][2], all(ld("c", f, k, e)["done"] for k in KD for e in H3)))
        else: todo.append("part 2")
        if have([("c", f, k, e) for k in GR for e in (.4, .25)]):
            g = [[GG.miss(f, ld("c", f, k, e)["q"], st) for st, k in ((1, "group1"), (2, "group2"))] for e in (.4, .25)]; a = [min(v) <= .1 and max(v) >= -.1 for v in g]; h = all(a); O["3"] = dict(miss=g, holds=h); miss += ["3: groups"] * (not h); P_("  part 3, groups, measured over model, dex, no stars and stars equal to gas: at 0.4 %+.3f %+.3f %s; at 0.25 %+.3f %+.3f %s: %s" % (*g[0], "agree" if a[0] else "miss", *g[1], "agree" if a[1] else "miss", "HOLDS" if h else "MISSES"))
        else: todo.append("part 3")
        for M in (1e11, 3e11):
            A = [(i, t, x) for x in XM for t in TM for i in HM]; J = [("m", f, M, *a, c) for a in A for c in ("merger", "control")]
            if not have(J): todo.append("part 5, %g (%d of %d runs in)" % (M, sum(os.path.exists(path(a)) for a in J), len(J))); continue
            q = [ld("m", f, M, *a, "merger") for a in A]; c = [ld("m", f, M, *a, "control") for a in A]; r = [j for j in range(16) if c[j]["on"]]; off = [j for j in r if not q[j]["on"]]; apart = [j for j in r if q[j]["small"] > .05]; h = len(r) >= 12 and len(off) <= 2 and len(apart) <= 2; run += [("merger", M, *a, z["broken"]) for a, z in zip(A, q)]
            O["5 %g" % M] = dict(readings=len(r), off=len(off), apart=len(apart), holds=h, worst=[z["worst"] for z in q], control=[z["worst"] for z in c], small=[z["small"] for z in q], broken=[z["broken"] for z in q]); miss += ["5: mergers of %g Msun" % M] * (not h); nm = lambda j: "history %d at %g Gyr, x %g" % A[j]
            P_("  part 5, mergers of %.0e Msun: %d readings, %d off the law, %d not one halo: %s; worst miss %+.3f; largest smaller mark %.3f; broken share at most %.3f (controls %.3f)" % (M, len(r), len(off), len(apart), "HOLDS" if h else "MISSES", worst(q)["worst"], max(z["small"] for z in q), max(z["broken"] for z in q), max(z["broken"] for z in c)))
            for j in range(16): P_("      %-34s miss %+.3f at %3.0f kpc%s, control %+.3f%s; smaller mark %.3f%s; broken %.3f; healed %.0f" % (nm(j), q[j]["worst"], q[j]["at"], "" if q[j]["on"] else " OFF", c[j]["worst"], "" if c[j]["on"] else " OFF, no reading", q[j]["small"], "" if q[j]["small"] <= .05 else " NOT ONE", q[j]["broken"], q[j]["CHEAL"]))
        away = [r for r in run if r[-1] > .10]; O["6"] = dict(away=away, holds=not away); P_("  part 6, no runaway: %d of %d bodies with more than 0.10 broken: %s%s" % (len(away), len(run), "HOLDS" if not away else "MISSES", "; " + "; ".join(str(r) for r in away) if away else ""))
        wd = "NOT EVALUABLE" if not known else "NOT COMPLETE (%s)" % "; ".join(todo) if todo else "THE LAW HOLDS" if not miss and not away else "ALL BUT ONE" if len(miss) == 1 and not away else "IT DOES NOT"; O["word"] = wd; O["miss"] = miss; P_("  WORD %s: %s%s" % (f, wd, "; misses: " + "; ".join(miss + ["6: runaway"] * bool(away)) if miss or away else ""))
    P_("\n" + END); open(HERE + "/grh6b_grade.out", "w").write("\n".join(LG) + "\n"); json.dump(OUT, open(HERE + "/grh6b_grade.json", "w"), indent=0, default=float)

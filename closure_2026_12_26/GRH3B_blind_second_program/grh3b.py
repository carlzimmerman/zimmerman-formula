"""GRH3B: the runs and the grade.  nice -n 10 python3 -W ignore -B grh3b.py main|beside N   |   grade -> grh3b_grade.out / .json
Runs lie in _external_data/grh3b. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import json, time
from concurrent.futures import ProcessPoolExecutor, as_completed
from grh3b_lib import *
import gwp_grid as G
HERE = os.path.dirname(os.path.abspath(__file__)); FTS = ("canonical", "alt"); MG = (1e9, 1e10, 1e11, 3e11); MW = 6.6e10; H3 = (.4, .25, .6); KD = ("xcop", "clash"); FEW = (3, 6, 9, 10)
ROW = dict(main={}, nosp=dict(nosp=1.), wmean=dict(wmean=1.))
path = lambda a: BIG + ("/cl/" if a[0] == "c" else "/gal/") + "_".join("%g" % x if isinstance(x, float) else str(x) for x in a[1:]) + ".json"
def jobs(md):
    if md == "main": return [("g", f, M, i, "main") for i in (0, 3, 6, 9, 1, 4, 7, 10, 2, 5, 8, 11) for M in (MW, *MG) for f in FTS] + [("c", f, k, e, "main") for e in H3 for k in KD for f in FTS]
    return [("g", f, M, i, "nosp") for M in (MW, 3e11, 1e11) for i in FEW for f in FTS] + [("g", f, MW, i, "wmean") for i in FEW for f in FTS]
def job(a):
    p = path(a); t = time.time()
    if not os.path.exists(p):
        z = gal(a[1], a[2], a[3], **ROW[a[4]]) if a[0] == "g" else clu(a[2], a[1], a[3], **ROW[a[4]]); z["sec"] = time.time() - t; json.dump(z, open(p + ".tmp", "w")); os.replace(p + ".tmp", p)
    return a, time.time() - t
ld = lambda *a: json.load(open(path(a)))
if __name__ == "__main__":
    md = sys.argv[1]; known = os.path.exists(HERE + "/grh3b_check.out") and "ALL PASS" in open(HERE + "/grh3b_check.out").read()
    if md != "grade":
        assert known; J = [a for a in jobs(md) if not os.path.exists(path(a))]; t = time.time()
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            for n, z in enumerate(as_completed([ex.submit(job, a) for a in J])): print("%d of %d, %.0f s: %s, %.0f s" % (n + 1, len(J), time.time() - t, z.result()[0], z.result()[1]), flush=True)
        print("done"); sys.exit()
    LG = []; OUT = {}
    def P_(s): print(s); LG.append(s)
    for f in FTS:
        P_("\n[%s] known answers %s" % (f, "ALL PASS" if known else "NOT PASSED")); OUT[f] = {}
        for M in MG:
            q = [ld("g", f, M, i, "main") for i in range(12)]; n, n6 = sum(z["on"] for z in q), sum(z["on"] for z in q[:6]); w = max(q, key=lambda z: abs(z["worst"])); half = max(max(abs(d) for r, d in zip(z["rr"], z["d"]) if r <= z["R"] / 2 * 1.001) for z in q)
            OUT[f]["%g" % M] = dict(on=n, on6=n6, holds=bool(n >= 10 and n6 >= 5), worst=[z["worst"] for z in q]); P_("  %.0e Msun: on the law %d of 12, %d of histories 0 to 5: %s; worst miss %+.3f dex at %.0f of %.0f kpc (history %d); inside R/2 %.3f; at R by history %s; broken inside R at most %.4f; share of the push, largest anywhere, by history %s" % (M, n, n6, "HOLDS" if n >= 10 and n6 >= 5 else "DOES NOT HOLD", w["worst"], w["at"], w["R"], q.index(w), half, " ".join("%+.3f" % z["d"][-1] for z in q), max(z["free"][-1] for z in q), " ".join("%.3f" % max(z["share"][:7]) for z in q)))
        q = [ld("g", f, MW, i, "main") for i in range(12)]; top = [max(z["share"][:7]) for z in q]; n = sum(x <= .10 for x in top); OUT[f]["share"] = dict(spared=n, holds=n >= 10, top=top)
        P_("  6.6e10 Msun, share of the push: spared in %d of 12: %s; largest %.4f; by history %s" % (n, "SPARED" if n >= 10 else "NOT SPARED", max(top), " ".join("%.4f" % x for x in top))); P_("    largest of the twelve at 20 30 45 60 80 100 kpc and R (%.0f): %s; on the law %d of 12, worst %+.3f" % (q[0]["R"], " ".join("%.4f" % max(z["share"][j] for z in q) for j in range(7)), sum(z["on"] for z in q), max((z["worst"] for z in q), key=abs)))
        if all(os.path.exists(path(("c", f, k, e, "main"))) for k in KD for e in H3):
            w = G.word(f, lambda k, e: ld("c", f, k, e, "main")); o = [json.load(open(ROOT + "/_external_data/gwp14/cl/%s_%s_%g_main.json" % (f, k, .4)))["q"] for k in KD]
            OUT[f]["clusters"] = dict(word=w[0], C100=w[1], C300=w[2]); P_("  clusters at 0.4, 0.25, 0.6: %s; C at 100 kpc %s, at 300 kpc %s; at 0.4 each way alone %+.2f %+.2f; all runs to their end: %s; settled inside 100, 300, 700 kpc at 0.4: %s" % (w[0], " ".join("%+.2f" % x for x in w[1]), " ".join("%+.2f" % x for x in w[2]), w[3][1], w[3][2], all(ld("c", f, k, e, "main")["done"] for k in KD for e in H3), "; ".join(k + " " + " ".join("%.2f" % ld("c", f, k, .4, "main")["settled"][j] for j in (0, 2, 4)) for k in KD)))
        for r in ("nosp", "wmean"):
            for M in (MW, 1e11, 3e11):
                if all(os.path.exists(path(("g", f, M, i, r))) for i in FEW): q, q0 = [ld("g", f, M, i, r) for i in FEW], [ld("g", f, M, i, "main") for i in FEW]; P_("  beside, %s, %g Msun, histories 3 6 9 10: worst miss %s (main %s), largest share %s (main %s)" % (dict(nosp="spreading charge does not touch its own stream", wmean="cosmic mean taken off D_k")[r], M, *[" ".join("%+.3f" % z["worst"] for z in y) for y in (q, q0)], *[" ".join("%.3f" % max(z["share"][:7]) for z in y) for y in (q, q0)]))
    P_("\n" + END); open(HERE + "/grh3b_grade.out", "w").write("\n".join(LG) + "\n"); json.dump(OUT, open(HERE + "/grh3b_grade.json", "w"), indent=0)

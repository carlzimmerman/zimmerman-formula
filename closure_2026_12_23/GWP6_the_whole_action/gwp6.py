"""GWP6 runs and grade, section 3 of FROZEN_CRITERIA.md (05b9fe1d8a) and amendment A1 (156636277f): clusters with nodes 3 per cent apart, galaxies with 5.
  python3 -W ignore -B gwp6.py main|rows N [canonical alt]
  python3 -W ignore -B gwp6.py grade [canonical alt]    -> gwp6_grade.out / .json
Runs lie in _external_data/gwp6. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, time; from concurrent.futures import ProcessPoolExecutor
from gwp6_lib import *; import gwp_grid as G; EE, KD, MG = (.4, .25, .6), ("xcop", "clash"), (1e9, 1e10, 1e11); LG = []
def P(s=""): print(s, flush=True); LG.append(s)
def path(a): return BIG + ("/cl/" if a[0] == "c" else "/gal/") + "_".join(("%g" % x if isinstance(x, float) else str(x)) for x in a[1:]) + ".json"
def save(p, o): json.dump(o, open(p + ".tmp", "w")); os.replace(p + ".tmp", p)
def job(a):
    p = path(a); t = time.time()
    if not os.path.exists(p): o = cluster(a[1], a[2], a[3], nodes=a[4], step=a[5] if len(a) > 5 else None) if a[0] == "c" else galaxy(a[1], a[2], a[3], nodes=a[4], each=a[5]); o["sec"] = time.time() - t; save(p, o)
    return p
c_ = lambda f, h=3., E=EE, st=(): [("c", k, f, e, h) + st for e in E for k in KD]
g_ = lambda f, MM=(1e9, 1e11, 1e10), h=5., each=6: [("g", f, M, i, h, each) for M in MM for i in range(12)]
MODE = dict(main=lambda f: g_(f) + c_(f), rows=lambda f: g_(f, h=3.) + g_(f, h=8.) + g_(f, (1e11,), each=12) + c_(f, 5.) + c_(f, 8.) + c_(f, E=(.4,), st=(.15,)))
ld = lambda a: json.load(open(path(a))); F_ = lambda v: " ".join("%+5.1f" % x for x in v); have = lambda J: all(os.path.exists(path(a)) for a in J)
def cw(f, key=100., ce=.2, h=3.): return G.word(f, lambda k, e: ld(("c", k, f, e, h)), key, ce)
def ctl(f, key=100., ce=.2): return G.word(f, lambda k, e: json.load(open(T.BIG + "/runs/%s_%s_t0_j0.35_e%g_nopush.json" % (k, f, e))), key, ce)
def gal(f, h=5.): return [[ld(a) for a in g_(f, (M,), h=h)] for M in MG]
def both(f, hc=3., h=5.): b, q = cw(f, h=hc), gal(f, h); n = [sum(a["on"] for a in y) for y in q]; return b, n, "HOLDS" if b[0] == "FITS" and min(n) >= 10 else "BREAKS" if b[0] == "SHUT" or min(n) < 10 else "CANNOT TELL"
if __name__ == "__main__":
    md, FO = sys.argv[1], [f for f in FT if f in sys.argv[2:]] or list(FT)
    if md in MODE:
        assert "ALL PASS" in open(HERE + "/gwp6_check.out").read(); J = [a for z in zip(*[MODE[md](f) for f in FO]) for a in z if not os.path.exists(path(a))]; t = time.time()
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            for i, p in enumerate(ex.map(job, J)):
                if (i + 1) % 12 == 0: print(md, i + 1, "of", len(J), "%.0f s" % (time.time() - t), flush=True)
        print("done", md, len(J), "%.0f s" % (time.time() - t)); sys.exit()
    OUT = {}; known = "ALL PASS" in open(HERE + "/gwp6_check.out").read()
    for f in FO:
        c, (w, n, y) = ctl(f), both(f); q = gal(f); wd = "NOT EVALUABLE" if c[0] != "FITS" or not known else {"HOLDS": "THE WHOLE ACTION HOLDS", "BREAKS": "THE BAND BREAKS IT"}.get(y, y); fr = []
        P("\n%s: the switch at %.1f km/s today, falling as H0/H(z); all of the action's forces" % (f, SC["OWN", f])); P("  clusters: C at 100 kpc (histories 0.4, 0.25, 0.6) %s, at 300 kpc %s; each way of weighing alone %s: %s   (control %s)" % (F_(w[1]), F_(w[2]), F_(w[3][1:3]), w[0], c[0]))
        P("  galaxies on the law, of 12, at 1e9 1e10 1e11: %s; worst miss %s dex, middle miss %s: %s" % (n, " ".join("%+.3f" % max((a["worst"] for a in y_), key=abs) for y_ in q), " ".join("%+.3f" % float(np.median([a["worst"] for a in y_])) for y_ in q), "HOLDS" if min(n) >= 10 else "FAILS"))
        for t in (1., 2., 3., 4., 5., 8., 13.): P("    at %4.1f Gyr: share of the galaxies' own charge where calm matter does not hold together, middle (largest) of 12: %s" % (t, "  ".join("%.3f (%.3f)" % (np.median(v), max(v)) for v in [[min(a["band"], key=lambda b: abs(b[0] - t))[4] for a in y_] for y_ in q])))
        for tx, key, ce in (("weighed at 150 kpc", 150., .2), ("weighed at 200 kpc", 200., .2), ("masses 20 per cent lower", "low", .2), ("stars twice as heavy", "stars", .2), ("common error 0.3", 100., .3)): b = cw(f, key, ce); P("    %-26s C %s | %s: %s" % (tx, F_(b[1]), F_(b[2]), b[0]))
        if have(MODE["rows"](f)):
            for tx, hc, h in (("finer nodes for galaxies (3), coarser for clusters (5)", 5., 3.), ("nodes 8 per cent apart", 8., 8.)): b, m, y = both(f, hc, h); fr += [tx] * (y != "HOLDS"); P("    %-26s C %s | %s: %s; galaxies %s of 12: %s" % (tx, F_(b[1]), F_(b[2]), b[0], m, y))
            m = sum(ld(a)["on"] for a in g_(f, (1e11,), each=12)); fr += ["twice the shells"] * (m < 10); P("    twice the shells at 1e11: %d of 12" % m); z = [G.score(f, *[ld(("c", k, f, .4, 3.) + t_) for k in KD], key=r_)[0] for t_ in ((), (.15,)) for r_ in (100., 300.)]; P("    clusters, history 0.4, half the time step: C %+.2f %+.2f against %+.2f %+.2f" % (*z[2:], *z[:2]))
        OUT[f] = dict(word=wd, C100=w[1], C300=w[2], alone=w[3][1:3], gal=n, fragile=fr); P("  WORD %s: %s" % (f, wd + (", FRAGILE (%s)" % "; ".join(fr) if fr and wd == "THE WHOLE ACTION HOLDS" else "")))
    P("\n" + END); json.dump(OUT, open(HERE + "/gwp6_grade.json", "w"), indent=0); open(HERE + "/gwp6_grade.out", "w").write("\n".join(LG) + "\n")

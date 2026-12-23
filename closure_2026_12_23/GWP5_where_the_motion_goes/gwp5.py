"""GWP5 runs and grade, section 3 of FROZEN_CRITERIA.md (cf19557363).
  python3 -W ignore -B gwp5.py main|rows|fast N [canonical alt]     fast: tau 0.5, no vote
  python3 -W ignore -B gwp5.py grade [canonical alt]    -> gwp5_grade.out / .json
Runs lie in _external_data/gwp5. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, time; from concurrent.futures import ProcessPoolExecutor
from gwp5_lib import *; import gwp_grid as G; EE, KD, MG = (.4, .25, .6), ("xcop", "clash"), (1e9, 1e10, 1e11); LG = []
def P(s=""): print(s, flush=True); LG.append(s)
def path(a): return BIG + ("/cl/" if a[0] == "c" else "/gal/") + "_".join(("%g" % x if isinstance(x, float) else str(x)) for x in a[1:]) + ".json"
def save(p, o): json.dump(o, open(p + ".tmp", "w")); os.replace(p + ".tmp", p)
def job(a):
    p = path(a); t = time.time()
    if not os.path.exists(p): o = cluster(a[1], a[2], a[3], tau=a[4], vtf=a[5], seed=a[6]) if a[0] == "c" else galaxy(a[1], a[2], a[3], tau=a[4], vtf=a[5], seed=a[6], each=a[7]); o["sec"] = time.time() - t; save(p, o)
    return p
c_ = lambda f, tau=2., vt=1., seed=1: [("c", k, f, e, tau, vt, seed) for e in EE for k in KD]
g_ = lambda f, MM=(1e9, 1e11, 1e10), tau=2., vt=1., seed=1, each=6: [("g", f, M, i, tau, vt, seed, each) for M in MM for i in range(12)]
MODE = dict(main=lambda f: c_(f) + g_(f), rows=lambda f: c_(f, vt=.7) + c_(f, vt=1.5) + c_(f, seed=2) + g_(f, vt=.7) + g_(f, vt=1.5) + g_(f, seed=2) + g_(f, (1e9,), each=12), fast=lambda f: c_(f, tau=.5) + g_(f, tau=.5))
ld = lambda a: json.load(open(path(a))); F_ = lambda v: " ".join("%+5.1f" % x for x in v); have = lambda J: all(os.path.exists(path(a)) for a in J)
def cw(f, key=100., ce=.2, tau=2., vt=1., seed=1): return G.word(f, lambda k, e: ld(("c", k, f, e, tau, vt, seed)), key, ce)
def ctl(f, key=100., ce=.2): return G.word(f, lambda k, e: json.load(open(T.BIG + "/runs/%s_%s_t0_j0.35_e%g_nopush.json" % (k, f, e))), key, ce)
def gal(f, **k): return [[ld(a) for a in g_(f, (M,), **k)] for M in MG]
def both(f, **k): b, q = cw(f, **k), gal(f, **k); n = [sum(a["on"] for a in y) for y in q]; return b, n, "CLOSE" if b[0] == "FITS" and min(n) >= 10 else "DO NOT CLOSE" if b[0] == "SHUT" or min(n) < 10 else "CANNOT TELL"
if __name__ == "__main__":
    md, FO = sys.argv[1], [f for f in FT if f in sys.argv[2:]] or list(FT)
    if md in MODE:
        assert "ALL PASS" in open(HERE + "/gwp5_check.out").read(); J = [a for z in zip(*[MODE[md](f) for f in FO]) for a in z if not os.path.exists(path(a))]; t = time.time()
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            for i, p in enumerate(ex.map(job, J)):
                if (i + 1) % 12 == 0: print(md, i + 1, "of", len(J), "%.0f s" % (time.time() - t), flush=True)
        print("done", md, len(J), "%.0f s" % (time.time() - t)); sys.exit()
    OUT = {}; known = "ALL PASS" in open(HERE + "/gwp5_check.out").read()
    for f in FO:
        c, (w, n, y) = ctl(f), both(f); q = gal(f); wd = "NOT EVALUABLE" if c[0] != "FITS" or not known else {"CLOSE": "THE BOOKS CLOSE", "DO NOT CLOSE": "THE BOOKS DO NOT CLOSE"}.get(y, y); fr = []
        P("\n%s: the switch at %.1f km/s today, thrown at %.1f km/s today, both falling as H0/H(z)" % (f, SC["OWN", f], 3 ** .5 * SC["OWN", f])); P("  clusters: C at 100 kpc (histories 0.4, 0.25, 0.6) %s, at 300 kpc %s; each way of weighing alone %s: %s   (control %s)" % (F_(w[1]), F_(w[2]), F_(w[3][1:3]), w[0], c[0]))
        P("  galaxies on the law, of 12, at 1e9 1e10 1e11: %s; worst miss %s dex, middle miss %s: %s" % (n, " ".join("%+.3f" % max((a["worst"] for a in y_), key=abs) for y_ in q), " ".join("%+.3f" % float(np.median([a["worst"] for a in y_])) for y_ in q), "HOLDS" if min(n) >= 10 else "FAILS"))
        for M, z in zip(MG, q): P("    %.0e Msun: of the charge inside R thrown at least once, middle (largest) %.3f (%.3f); thrown out of R, over the charge inside it %.3f (%.3f), now at %.1f R in the middle case; calm matter holds together (M > 0) in %d of 12" % (M, np.median([a["inR"] for a in z]), max(a["inR"] for a in z), np.median([a["left"] for a in z]), max(a["left"] for a in z), np.median([a["far"] for a in z]), sum(min(b[1] for b in a["band"] if b[0] > Q.T0 * Q.TU - 1.02) > 0 for a in z)))
        P("    clusters: share inside 300 kpc thrown at least once %s (X-COP kind, then CLASH, histories 0.4 0.25 0.6)" % " ".join("%.3f" % ld(("c", k, f, e, 2., 1., 1))["in300"] for k in KD for e in EE))
        for tx, key, ce in (("weighed at 150 kpc", 150., .2), ("weighed at 200 kpc", 200., .2), ("masses 20 per cent lower", "low", .2), ("stars twice as heavy", "stars", .2), ("common error 0.3", 100., .3)): b = cw(f, key, ce); P("    %-26s C %s | %s: %s" % (tx, F_(b[1]), F_(b[2]), b[0]))
        if have(MODE["rows"](f)):
            for tx, k in (("thrown at 0.7 times the speed", dict(vt=.7)), ("thrown at 1.5 times the speed", dict(vt=1.5)), ("another seed", dict(seed=2))): b, m, y = both(f, **k); fr += [tx] * (y != "CLOSE"); P("    %-30s C %s | %s: %s; galaxies %s of 12: %s" % (tx, F_(b[1]), F_(b[2]), b[0], m, y))
            m = sum(ld(a)["on"] for a in g_(f, (1e9,), each=12)); fr += ["twice the shells"] * (m < 10); P("    twice the shells at 1e9: %d of 12" % m)
        if have(MODE["fast"](f)): b, m, y = both(f, tau=.5); P("    BESIDE, NO VOTE, tau 0.5 Gyr: C %s | %s: %s; galaxies %s of 12: %s" % (F_(b[1]), F_(b[2]), b[0], m, y))
        OUT[f] = dict(word=wd, C100=w[1], C300=w[2], alone=w[3][1:3], gal=n, fragile=fr); P("  WORD %s: %s" % (f, wd + (", FRAGILE (%s)" % "; ".join(fr) if fr and wd == "THE BOOKS CLOSE" else "")))
    P("\n" + END); json.dump(OUT, open(HERE + "/gwp5_grade.json", "w"), indent=0); open(HERE + "/gwp5_grade.out", "w").write("\n".join(LG) + "\n")

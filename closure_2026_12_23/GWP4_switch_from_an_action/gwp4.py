"""GWP4 runs and grade: T3 and T4 of FROZEN_CRITERIA.md (2a8ae1d315).
  python3 -W ignore -B gwp4.py main N canonical:OWN alt:FIXED     12 galaxies at three masses and 6 clusters per footing, only calm charge makes the push
  python3 -W ignore -B gwp4.py grade canonical:OWN alt:FIXED | MUTATE   -> gwp4_grade.out / .json, gwp4_MUTATE.out (exit 1)
Runs lie in _external_data/gwp4. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, time; from concurrent.futures import ProcessPoolExecutor
from gwp4_lib import *; import gwp_grid as G; EE, KD, MG = (.4, .25, .6), ("xcop", "clash"), (1e9, 1e10, 1e11); LG = []; OUTN = os.environ.get("GWP4_OUT", "gwp4_grade")
def P(s=""): print(s, flush=True); LG.append(s)
def cpath(k, f, e, s, x=1.): return BIG + "/cl/%s_%s_e%g_%s_x%g.json" % (k, f, e, s, x)
def gpath(f, M, i, s): return BIG + "/gal/%s_%.0e_%02d_%s.json" % (f, M, i, s)
def save(p, o): json.dump(o, open(p + ".tmp", "w")); os.replace(p + ".tmp", p)
def job(a):
    t = time.time()
    if a[0] == "c":
        _, k, f, e, s, x = a; p = cpath(k, f, e, s, x)
        if not os.path.exists(p): o = cluster(k, f, e, s, x); o["sec"] = time.time() - t; save(p, o)
    else:
        _, f, M, i, s = a; p = gpath(f, M, i, s)
        if not os.path.exists(p): rr, R, d, g, B = galaxy(f, M, i, s); y, w, at = L.on_law(rr, R, d); save(p, dict(on=y, worst=w, at=at, R=R, rr=rr.tolist(), d=d.tolist(), band=B, sec=time.time() - t))
    return p
ld = lambda p: json.load(open(p)); F_ = lambda v: " ".join("%+5.1f" % x for x in v)
def cw(s, f, key=100., ce=.2): return G.word(f, lambda k, e: ld(cpath(k, f, e, s)), key, ce)
def ctl(f, key=100., ce=.2): return G.word(f, lambda k, e: ld(T.BIG + "/runs/%s_%s_t0_j0.35_e%g_nopush.json" % (k, f, e)), key, ce)
if __name__ == "__main__":
    md = sys.argv[1]; S = dict(a.split(":") for a in sys.argv[2:] if ":" in a)
    if md == "main":
        assert "ALL PASS" in open(HERE + "/gwp4_check.out").read() and "ALL PASS" in open(HERE + "/gwp4_band.out").read(); J = [("c", k, f, e, s, 1.) for e in EE for f, s in S.items() for k in KD] + [("g", f, M, i, s) for M in (1e9, 1e11, 1e10) for i in range(12) for f, s in S.items()]; J = [a for a in J if not os.path.exists(cpath(*a[1:]) if a[0] == "c" else gpath(*a[1:]))]; t = time.time()
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            for i, p in enumerate(ex.map(job, J)):
                if (i + 1) % 12 == 0: print("main", i + 1, "of", len(J), "%.0f s" % (time.time() - t), flush=True)
        print("done", len(J), "%.0f s" % (time.time() - t)); sys.exit()
    if md == "MUTATE":
        J = [("c", k, "alt", .4, "OWN", 10.) for k in KD]
        with ProcessPoolExecutor(2) as ex: list(ex.map(job, J))
        w = G.word("alt", lambda k, e: ld(cpath(k, "alt", .4, "OWN", 10.)), 100., .2); P("the switch ten times higher (alt, history 0.4 read for all): C at 100 kpc %+.1f: %s; FITS is refused: exit %d" % (w[1][0], w[0], w[0] != "FITS")); P(END); open(HERE + "/gwp4_MUTATE.out", "w").write("\n".join(LG) + "\n"); sys.exit(int(w[0] != "FITS"))
    OUT = {}; T12 = "ALL PASS" in open(HERE + "/gwp4_band.out").read()
    for f, s in S.items():
        c, w = ctl(f), cw(s, f); q = [[ld(gpath(f, M, i, s)) for i in range(12)] for M in MG]; n = [sum(a["on"] for a in y) for y in q]; gw = "HOLDS" if min(n) >= 10 else "FAILS"; t4 = "NOT EVALUABLE" if c[0] != "FITS" else "WINDOW" if w[0] == "FITS" and gw == "HOLDS" else "NO WINDOW" if w[0] == "SHUT" or gw == "FAILS" else "CANNOT TELL"
        P("\n%s, setting %s (%.1f km/s today%s), only calm charge makes the push" % (f, s, SC[s, f], "" if s == "FIXED" else ", falling as H0/H(z)")); P("  clusters: C at 100 kpc (histories 0.4, 0.25, 0.6) %s, at 300 kpc %s; each way of weighing alone %s: %s   (control %s)" % (F_(w[1]), F_(w[2]), F_(w[3][1:3]), w[0], c[0]))
        P("  galaxies on the law, of 12, at 1e9 1e10 1e11: %s; worst miss %s dex, middle miss %s: %s" % (n, " ".join("%+.3f" % max((a["worst"] for a in y), key=abs) for y in q), " ".join("%+.3f" % float(np.median([a["worst"] for a in y])) for y in q), gw)); P("  T4: " + t4)
        last = [[[b for b in a["band"] if b[0] > Q.T0 * Q.TU - 1.02] for a in y] for y in q]; h = [sum(min(b[1] for b in z) > 0 for z in y) for y in last]; t3 = "HOLDS" if min(h) >= 10 else "BREAKS UP"
        P("  T3, last 1 Gyr, 2 kpc to R: galaxies whose calm matter holds together everywhere, of 12: %s; smallest M %s; deepest push %s s_c^2; fastest random speed %s s_c: %s" % (h, " ".join("%.2f" % min(b[1] for z in y for b in z) for y in last), " ".join("%.2f" % max(b[2] for z in y for b in z) for y in last), " ".join("%.2f" % max(b[3] for z in y for b in z) for y in last), t3))
        for t in (1., 2., 3., 5., 8., 13.): P("    at %4.1f Gyr: share of the galaxies' own charge in the band, middle (largest) of 12: %s" % (t, "  ".join("%.3f (%.3f)" % (np.median(v), max(v)) for v in [[min(a["band"], key=lambda b: abs(b[0] - t))[4] for a in y] for y in q])))
        for tx, key, ce in (("weighed at 150 kpc", 150., .2), ("weighed at 200 kpc", 200., .2), ("masses 20 per cent lower", "low", .2), ("stars twice as heavy", "stars", .2), ("common error 0.3", 100., .3)): b = cw(s, f, key, ce); P("    %-26s C %s | %s: %s" % (tx, F_(b[1]), F_(b[2]), b[0]))
        wd = "NOT EVALUABLE" if not T12 or t4 == "NOT EVALUABLE" else "AN ACTION GIVES THE SWITCH" if t3 == "HOLDS" and t4 == "WINDOW" else "NOT THIS ONE" if t3 == "BREAKS UP" or t4 == "NO WINDOW" else "CANNOT TELL"; OUT[f] = dict(setting=s, word=wd, T3=t3, T4=t4, C100=w[1], C300=w[2], alone=w[3][1:3], gal=n, holds=h); P("  WORD %s: %s" % (f, wd))
    P("\n" + END); json.dump(OUT, open(HERE + "/%s.json" % OUTN, "w"), indent=0); open(HERE + "/%s.out" % OUTN, "w").write("\n".join(LG) + "\n")

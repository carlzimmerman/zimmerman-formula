"""DHC2, the vote (FROZEN_CRITERIA.md section 2).
  python3 -W ignore -B dhc2.py check N     run N     grade -> dhc2_check.out, dhc2_grade.out / .json
Runs lie in _external_data/dhc2. Grades and lines are GWP14's own functions. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, time; from concurrent.futures import ProcessPoolExecutor, as_completed
from dhc2_lib import *; import gwp14 as V; HERE = os.path.dirname(os.path.abspath(__file__)); LG = []; FO = ("canonical", "alt"); E3 = (.4, .25, .6); KD = ("xcop", "clash"); GR = ("group1", "group2")
ROW = dict(main=dict(hold=1 / 6), third=dict(hold=1 / 3), both=dict(hold=1 / 6, still=1 / 6)); P_ = lambda s="": (print(s, flush=True), LG.append(s)); FF = lambda v: " ".join("%+.2f" % x for x in v)
def path(a): return BIG + "/cl/" + "_".join(("%g" % x if isinstance(x, float) else str(x)) for x in a) + ".json"
def job(a):
    p = path(a); t = time.time(); f, k, e, r = a; z = cluster(k, f, e, **ROW[r]); z["sec"] = time.time() - t; json.dump(z, open(p + ".tmp", "w")); os.replace(p + ".tmp", p); return a, z
def box(a):
    """STO1's box: a gas in one place, K q = 100 at 200 km/s, q 0.2. rest: share at rest; the others share one speed. Gives breakings, and the charge that broke among those at rest and among the moving"""
    n, rest, stream, hold, wb, odds, seed = a; x = NEW[1]; g = np.random.default_rng(seed); b = int(math.log(100 / .02) / math.log(1.1)); lo, hi = .02 * 1.1 ** b, .02 * 1.1 ** (b + 1); r = g.uniform(lo ** 3, hi ** 3, n) ** (1 / 3); m = np.full(n, 1e7); vol = 4 / 3 * math.pi * (hi ** 3 - lo ** 3); q = np.arange(n) < rest * n
    v, l2 = np.full(n, float(stream)), np.zeros(n); v[q] = 0; cf, Y = np.ones(n), np.zeros(n); law(x, dict(k=100., wb=wb, graze=.2, hold=hold)); put(x, VF2=30. ** 2); x.books_reset(C.c_ulonglong(seed)); p = lambda z: z.ctypes.data_as(C.POINTER(C.c_double))
    x.box.argtypes = [C.c_int] + [C.POINTER(C.c_double)] * 6 + [C.c_double, C.c_long]; x.box.restype = None; x.box(n, p(r), p(v), p(l2), p(m), p(cf), p(Y), odds / (100. * CM2G * 200 * m.sum() / vol), 1); return float((m * (1 - cf))[q].sum() / m.sum()), float((m * (1 - cf))[~q].sum() / m.sum())
def one(k):
    if k[0] == "grp": z = cluster("group1", "canonical", .4, hold=0.); d = json.load(open(BIG14 + "/cl/canonical_group1_0.4_main.json")); return max(abs(p / q - 1) for p, q in zip(z["q"], d["q"]))
    return tuple(np.mean([box((*k[1:], i)) for i in range(400)], axis=0))
def grade(f, big, r, groups=True):
    V.BIG = big; w = V.fits(f, r, E3); gm = [[V.GG.miss(f, V.ld("c", f, k, e, r if big != BIG14 else "main")["q"], st) for st, k in ((1, "group1"), (2, "group2"))] for e in (.4, .25)] if groups else None; ok = groups is False or V.agree(gm[0]) and V.agree(gm[1])
    return w, gm, "NOTHING LOST" if w[0] == "FITS" and ok else "COSTS " + " AND ".join(["THE CLUSTERS (%s)" % w[0]] * (w[0] != "FITS") + ["THE GROUPS"] * (not ok))
if __name__ == "__main__":
    md = sys.argv[1]
    if md == "check":
        J = dict(grp=("grp",), new=("box", 4000, .5, 1000., 1., 450., .006), old=("box", 4000, .5, 1000., 0., 450., .006)); bad = 0
        with ProcessPoolExecutor(int(sys.argv[2])) as ex: Rr = dict(zip(J, ex.map(one, J.values())))
        def ok(c, s): global bad; bad += not c; P_(("PASS " if c else "FAIL ") + s)
        ok(Rr["grp"] < 1e-9, "(1) clause off, a stored run of GWP14 comes back: group 1, history 0.4, canonical, largest difference %.1e of the pull (1e-9 allowed)" % Rr["grp"]); t = .25 * .006 / .2 * 5
        a, b = Rr["new"], Rr["old"]; ok(a[0] == 0, "(2) half at rest, struck at 1000 km/s, w_b 450, with the clause: charge at rest that broke %.6f (0 needed)" % a[0]); ok(abs(a[1] / b[1] - 1) < .03, "    the moving half breaks as it did without the clause: %.5f against %.5f of all (within 3 per cent)" % (a[1], b[1])); ok(abs(b[0] / b[1] - 1) < .03, "    without the clause as much breaks at rest as moving: %.5f against %.5f (within 3 per cent)" % b)
        for f in FO: w = grade(f, BIG14, "nobreak", groups=False); ok(w[2] != "NOTHING LOST", "(3) sabotage, %s: nothing ever breaks -> %s" % (f, w[2]))
        P_("ALL PASS" if not bad else "%d FAILED" % bad); P_(END); open(HERE + "/dhc2_check.out", "w").write("\n".join(LG) + "\n"); sys.exit(int(bad > 0))
    if md == "run":
        assert "ALL PASS" in open(HERE + "/dhc2_check.out").read(); J = [(f, k, e, "main") for e in E3 for f in FO for k in KD] + [(f, k, e, "main") for e in (.4, .25) for f in FO for k in GR] + [(f, k, e, "third") for e in E3 for f in FO for k in KD] + [(f, k, .4, "both") for f in FO for k in KD]; J = [a for a in J if not os.path.exists(path(a))]; t = time.time(); n = 0
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            for z in as_completed([ex.submit(job, a) for a in J]): n += 1; a, z = z.result(); print("%2d of %d, %5.0f s | %-28s %4.0f s, pull over the law's at 100, 200, 300, 500 kpc %s" % (n, len(J), time.time() - t, " ".join(map(str, a)), z["sec"], " ".join("%.2f" % z["q"][j] for j in (1, 3, 4, 5))), flush=True)
        print("done"); sys.exit()
    OUT = {}; known = "ALL PASS" in open(HERE + "/dhc2_check.out").read()
    for f in FO:
        g0, g1, g2 = grade(f, BIG14, "main"), grade(f, BIG, "main"), grade(f, BIG, "third", groups=False); P_("\n%s: K 500 cm^2/g at 200 km/s, q 0.15, w_b 900 km/s, unchanged" % f)
        for lab, (w, gm, s) in (("GWP14, any charge breaks", g0), ("settled charge does not", g1), ("  settled = below a third", g2)): P_("  %-26s clusters %s: C in errors at 100 | 200 | 300 kpc, histories 0.4 0.25 0.6: %s%s -> %s" % (lab, w[0], " | ".join(FF([w[1][e, x][0] for e in E3]) for x in (100., 200., 300.)), "; groups at 0.4 and 0.25: " + "; ".join("%+.3f to %+.3f" % (min(a), max(a)) for a in gm) if gm else "", s))
        q = lambda big, k, e, r: np.array(json.load(open(big + "/cl/%s_%s_%g_%s.json" % (f, k, e, r)))["q"]); ch = {(k, e): np.log10(q(BIG, k, e, "main") / q(BIG14, k, e, "main")) for k, e in [(k, e) for k in KD for e in E3] + [(k, e) for k in GR for e in (.4, .25)]}
        P_("  change of the pull against GWP14's own run, dex, at 50, 100, 150, 200, 300, 500, 700, 1000 kpc: " + "; ".join("%s %g %s" % (k, e, FF(v)) for (k, e), v in ch.items()))
        P_("  beside, with STO1's clause as well, history 0.4: " + "; ".join("%s %s" % (k, FF(np.log10(q(BIG, k, .4, "both") / q(BIG14, k, .4, "main")))) for k in KD)); word = g1[2] if known else "NOT EVALUABLE"; fr = g2[2] != ("NOTHING LOST" if g1[0][0] == "FITS" else g2[2]); OUT[f] = dict(word=word, fragile=bool(fr), third=g2[2], gwp14=g0[2]); P_("  WORD %s: %s%s, one program" % (f, word, ", FRAGILE (settled = below a third)" if fr else ""))
    P_("\n" + END); open(HERE + "/dhc2_grade.out", "w").write("\n".join(LG) + "\n"); json.dump(OUT, open(HERE + "/dhc2_grade.json", "w"), indent=1)

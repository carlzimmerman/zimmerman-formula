"""HOD3, clusters and groups (FROZEN_CRITERIA.md sections 2 and 6).   python3 -W ignore -B hod3.py check N | run N [set ...] | grade
Runs lie in _external_data/hod3/cl as <foot>_<body>_<history>_<value>-<reading>-<row>.json. Grades and lines are GWP14's own functions. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, time; from concurrent.futures import ProcessPoolExecutor, as_completed
from hod3_lib import *; import gwp14 as V; HERE = os.path.dirname(os.path.abspath(__file__)); LG = []; E3 = (.4, .25, .6); KD = ("xcop", "clash"); GR = ("group1", "group2"); RADII = (50, 100, 150, 200, 300, 500, 700, 1000)
P_ = lambda s="": (print(s, flush=True), LG.append(s)); FF = lambda v: " ".join("%+.2f" % x for x in v)
ROW = dict(main={}, seed=dict(seed=2), hold=dict(hold=1 / 6), fine=dict(bins=2., nodes=1.5)); READ = dict(L=1., S=0.); VAL = [("Y0.1", "L"), ("Y0.2", "L"), ("S2", "L"), ("S2", "S")]
def path(a): return BIG + "/%s/" % ("gal" if a[0] == "g" else "cl") + "_".join(("%g" % x if isinstance(x, float) else str(x)) for x in a[1:]) + ".json"
def opts(r): v, rd, w = r.split("-"); return {**FLOOR[v], "letter": READ[rd], **ROW[w]}
def job(a):
    p = path(a); t = time.time()
    if os.path.exists(p): return a, json.load(open(p))
    k, f, b, e, r = a; z = galaxy(f, b, e, **opts(r)) if k == "g" else cluster(b, f, e, **opts(r)); z["sec"] = time.time() - t; json.dump(z, open(p + ".tmp", "w")); os.replace(p + ".tmp", p); return a, z
def sets(v, rd, w, f="alt"): r = "%s-%s-%s" % (v, rd, w); return [("c", f, k, e, r) for e in ((.4,) if w == "fine" else E3) for k in KD] + ([] if w == "fine" else [("c", f, k, e, r) for e in (.4, .25) for k in GR])
gal = lambda v, rd, f="alt": [("g", f, 3e11, i, "%s-%s-main" % (v, rd)) for i in (3, 6, 9, 10)]
def gas(a):
    """a gas in one place, one spread s of speeds, depth y the same everywhere: warmth, breakings, passes"""
    s, y, fl, seed = a; x = NEW[1]; g = np.random.default_rng(seed); n = 4000; b = int(math.log(100 / .02) / math.log(1.1)); lo, hi = .02 * 1.1 ** b, .02 * 1.1 ** (b + 1); r = g.uniform(lo ** 3, hi ** 3, n) ** (1 / 3); m = np.full(n, 1e7); vol = 4 / 3 * math.pi * (hi ** 3 - lo ** 3)
    v, l2, cf, Y = g.normal(0, s, n), (g.normal(0, s, (2, n)) ** 2).sum(0) * r * r, np.ones(n), np.full(n, float(y)); law(x, {**W0, **fl}); x.books_reset(C.c_ulonglong(seed)); p = lambda z: z.ctypes.data_as(C.POINTER(C.c_double))
    x.box.argtypes = [C.c_int] + [C.POINTER(C.c_double)] * 6 + [C.c_double, C.c_long]; x.box.restype = None; x.box(n, p(r), p(v), p(l2), p(m), p(cf), p(Y), .1 / (500. * CM2G * 200 * m.sum() / vol), 1); return [num(x, k) for k in ("HEAT", "NBRK", "NPASS", "NFAST")]
def depth_check(radii=(30., 60., 100., 200.)):
    """the depth the program gives a charge against the integral of the push over radius, from the law and the calm charge inside (group 1, today, in a run where nothing meets: with meetings nearly all the charge inside 300 kpc is free and there is no depth to read)"""
    import gwp14_lib as W; L = P.W5.LAST; cluster("group1", "alt", .4, k=0.); r, m = np.array(L["r"]), np.array(L["m"]); n = len(r); g = lambda k: np.array([getattr(NEW[0], k)()[i] for i in range(n)]); y, cf = g("y_now"), g("cf_now"); o = np.argsort(r); r, c, y, cf = r[o], np.cumsum((m * cf)[o]), y[o], cf[o]
    x = np.geomspace(1, 3000, 60000); D = 4.30091e-6 * np.interp(x, r, c) / x ** 2 / A0F["alt"]; E = np.linspace(0, 400, 4000001); E = np.concatenate([np.linspace(.0741 / (1 - .0741), 1, 20000), np.geomspace(1.0001, 1e5, 20000)]); h = A0F["alt"] * np.where(D <= .0741, 0, np.interp(D, np.maximum(.0741, E / (1 + E)) + .003 * E, E)); Y = np.concatenate([np.cumsum((.5 * (h[1:] + h[:-1]) * np.diff(x))[::-1])[::-1], [0]]); return [(R, float(np.median(y[i])), float(np.interp(R, x, Y))) for R in radii for i in [(cf > 0) & (abs(r / R - 1) < .1)] if i.sum() > 3]
A0F = dict(canonical=9.3603e-11 * 3.0856776e13, alt=1.1312e-10 * 3.0856776e13)
def one(k):
    if k[0] == "grp": z = cluster("group1", "canonical", .4); d = json.load(open(BIG14 + "/cl/canonical_group1_0.4_main.json")); return max(abs(p / q - 1) for p, q in zip(z["q"], d["q"]))
    if k[0] == "none": a = cluster("group1", "alt", .4, flv=1e6); b = cluster("group1", "alt", .4, k=0.); return max(abs(math.log10(p / q)) for p, q in zip(a["q"], b["q"])), a["nsoft"], a["nbrk"]
    if k[0] == "dep": return depth_check()
    return np.sum([gas((*k[1:4], i)) for i in range(*((60 * k[4], 60 * k[4] + 60) if len(k) > 4 else (0, 60)))], axis=0)
def grade(r, big=None, groups=True, f="alt"):
    V.BIG = big or BIG; w = V.fits(f, r, E3); gm = [[V.GG.miss(f, V.ld("c", f, k, e, r)["q"], st) for st, k in ((1, "group1"), (2, "group2"))] for e in (.4, .25)] if groups else None; ok = groups is False or V.agree(gm[0]) and V.agree(gm[1]); far = [(e, x, w[1][e, x][0]) for e in E3 for x in (100., 200., 300.) if abs(w[1][e, x][0]) >= 3]
    return w, gm, "KEEPS THEM" if w[0] == "FITS" and ok else "COSTS " + " AND ".join(["THE CLUSTERS (%s)" % w[0]] * (w[0] != "FITS") + ["THE GROUPS"] * (not ok)), far
def text(x): q = math.sqrt(x / 2); return math.erfc(q) + math.sqrt(2 * x / math.pi) * math.exp(-x / 2) * (1 + x / 3)
if __name__ == "__main__":
    md = sys.argv[1]
    if md == "check":
        J = {"grp": ("grp",), "none": ("none",), "g0": ("gas", 100., 1e4, {}), "gY": ("gas", 100., 1e5, dict(fly=.4)), "gS": ("gas", 100., 9e4, dict(fls=2.)), "gS3": ("gas", 100., 13.5e4, dict(fls=2.)), "dep": ("dep",), **{"%s%d" % (k, i): ("gas", 300., 1.8e6, o, i) for k, o in (("h0", {}), ("hL", dict(fls=2.)), ("hS", dict(fls=2., letter=0.))) for i in range(10)}}; bad = 0
        with ProcessPoolExecutor(int(sys.argv[2])) as ex: Z = dict(zip(J, ex.map(one, J.values())))
        for k in ("h0", "hL", "hS"): Z[k] = np.sum([Z["%s%d" % (k, i)] for i in range(10)], axis=0)
        def ok(c, s): global bad; bad += not c; P_(("PASS " if c else "FAIL ") + s)
        ok(Z["grp"] < 1e-9, "(1) no floor, a stored run of GWP14 comes back: group 1, history 0.4, canonical, largest difference %.1e of the pull (1e-9 allowed)" % Z["grp"])
        for k, w, n in (("gY", 200, "Y 0.4, y 1e5"), ("gS", 200, "S 2, y 9e4"), ("gS3", 300, "S 2, y 1.35e5")): a, b = Z[k][0] / Z["g0"][0], text(w * w / 2e4); ok(abs(a / b - 1) < .03, "(2) gas of 100 km/s each way, floor %d km/s (%s): warmth left %.4f, textbook %.4f (3 per cent)" % (w, n, a, b))
        ok(Z["hL"][1] == 0 and Z["h0"][1] > 0, "(2) gas of 300 km/s, floor 4000 km/s, LETTER: charge that broke %.3g, without a floor %.3g" % (Z["hL"][1], Z["h0"][1])); ok(abs(Z["hS"][1] / Z["h0"][1] - 1) < .03 and Z["hS"][0] < 1e-9 + Z["h0"][0], "(2) the same, SLOW ONLY: broke %.4g, without a floor %.4g (3 per cent)" % (Z["hS"][1], Z["h0"][1]))
        ok(len(Z["dep"]) > 2 and all(abs(b / c - 1) < .05 for a, b, c in Z["dep"]), "(added) depth of the push in (km/s)^2, the program's against the integral of the push, group 1 today, nothing meeting: %s (5 per cent)" % "; ".join("%.0f kpc %.4g, %.4g" % z for z in Z["dep"]))
        ok(Z["none"][0] < .01 and Z["none"][1] == 0 == Z["none"][2], "(3) a floor above every speed, group 1, 0.4, alt: %.4f dex from the run in which nothing meets (0.01); touches %g, breakings %g" % Z["none"])
        w = grade("nobreak", BIG14, groups=False); ok(w[2] != "KEEPS THEM", "(4) sabotage, stored clusters in which nothing breaks: %s" % w[2]); w = grade("main", BIG14); ok(w[2] == "KEEPS THEM", "    and GWP14's own runs, graded here: %s" % w[2])
        P_("ALL PASS" if not bad else "%d FAILED" % bad); P_(END); open(HERE + "/hod3_check.out", "w").write("\n".join(LG) + "\n"); sys.exit(int(bad > 0))
    if md == "depth":        # the depth again, farther out, where it changes with radius (DEPARTURES.md D8)
        z = depth_check((200., 300., 400., 500., 600., 800., 1000., 1300.)); s = ["depth of the push in (km/s)^2, group 1 today, nothing meeting, the program's and the integral of the push"] + ["  %5.0f kpc  %.4g  %.4g  %s" % (*a, "%.3f" % (a[1] / a[2]) if a[2] > 0 else "-") for a in z] + [END]; print("\n".join(s)); open(HERE + "/hod3_depth.out", "w").write("\n".join(s) + "\n"); sys.exit()
    if md == "run":
        assert "ALL PASS" in open(HERE + "/hod3_check.out").read(); J = []
        for s in sys.argv[3:]: v, rd, w = s.split("-"); J += gal(v, rd) if w == "gal" else sets(v, rd, w)
        J = [a for a in J if not os.path.exists(path(a))]; J.sort(key=lambda a: a[2] in GR); t = time.time(); n = 0
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            for z in as_completed([ex.submit(job, a) for a in J]): n += 1; a, z = z.result(); print("%2d of %d, %5.0f s | %-34s %4.0f s, %s; passes %.3g, fast ones below the floor %.3g" % (n, len(J), time.time() - t, " ".join(map(str, a[1:])), z["sec"], "worst %+.3f %s" % (z["worst"], "on" if z["on"] else "OFF") if a[0] == "g" else "pull over the law's at 100, 200, 300, 500 kpc %s, free %s" % (" ".join("%.2f" % z["q"][j] for j in (1, 3, 4, 5)), " ".join("%.2f" % x for x in z["free"])), z["npass"], z["nfast"]), flush=True)
        print("done"); sys.exit()
    have = lambda J: all(os.path.exists(path(a)) for a in J); OUT = {}; ld = lambda a: json.load(open(path(a))); known = "ALL PASS" in open(HERE + "/hod3_check.out").read(); g0 = grade("main", BIG14); P_("After FROZEN_CRITERIA.md section 2. Alt only. C: errors at 100 | 200 | 300 kpc for histories 0.4 0.25 0.6, plus: too light; groups: miss in dex of the two bodies at 0.4; 0.25")
    line = lambda n, g: P_("  %-34s clusters %s: C %s%s -> %s%s" % (n, g[0][0], " | ".join(FF([g[0][1][e, x][0] for e in E3]) for x in (100., 200., 300.)), "; groups " + "; ".join("%+.3f %+.3f" % tuple(a) for a in g[1]) if g[1] else "", g[2], " at " + ", ".join("%g, %.0f kpc %+.1f" % z for z in g[3]) if g[3] else "")); line("GWP14, no floor", g0); q14 = lambda k, e: np.array(json.load(open(BIG14 + "/cl/alt_%s_%g_main.json" % (k, e)))["q"])
    for v, rd in VAL:
        r = "%s-%s-" % (v, rd)
        if not have(sets(v, rd, "main")): P_("\n%s %s: not all in" % (v, rd)); continue
        P_("\n%s, %s" % (v, dict(L="LETTER", S="SLOW ONLY")[rd])); g = grade(r + "main"); line("main", g); Z = {a[2:4]: ld(a) for a in sets(v, rd, "main")}; P_("  meetings at w_b or more below the floor: %s" % ("none in any run, the two readings are one" if not any(z["nfast"] for z in Z.values()) else "; ".join("%s %g %.2g" % (*k, z["nfast"]) for k, z in Z.items())))
        P_("  change of the pull against GWP14's own run, dex, at %s kpc: %s" % (", ".join(map(str, RADII)), "; ".join("%s %g %s" % (*k, FF(np.log10(np.array(z["q"]) / q14(*k)))) for k, z in Z.items()))); P_("  free charge inside 100, 200, 300, 500, 700 kpc: %s" % "; ".join("%s %g %s" % (*k, " ".join("%.2f" % x for x in z["free"])) for k, z in Z.items())); fr = []
        for w, n in (("seed", "another seed"), ("hold", "settled charge does not break")):
            if have(sets(v, rd, w)): h = grade(r + w); line("row: " + n, h); fr += [n] * ((h[2] == "KEEPS THEM") != (g[2] == "KEEPS THEM"))
        if have(gal(v, rd)): P_("  beside, galaxies of 3e11 Msun, histories 3, 6, 9, 10: %s" % "; ".join("%+.3f %s" % (z["worst"], "on" if z["on"] else "OFF") for z in map(ld, gal(v, rd))))
        if have(sets(v, rd, "fine")): P_("  beside, places, nodes and steps half as wide, history 0.4, change of the pull in dex: %s" % "; ".join("%s %s" % (a[2], FF(np.log10(np.array(ld(a)["q"]) / np.array(Z[a[2:4]]["q"])))) for a in sets(v, rd, "fine")))
        OUT[v + "-" + rd] = dict(word=g[2] if known else "NOT EVALUABLE", fragile=fr); P_("  WORD, clusters and groups, alt, %s %s: %s%s, one program" % (v, dict(L="LETTER", S="SLOW ONLY")[rd], OUT[v + "-" + rd]["word"], ", FRAGILE (%s)" % "; ".join(fr) if fr else ""))
    P_("\n" + END); open(HERE + "/hod3_grade.out", "w").write("\n".join(LG) + "\n"); json.dump(OUT, open(HERE + "/hod3_grade.json", "w"), indent=1)

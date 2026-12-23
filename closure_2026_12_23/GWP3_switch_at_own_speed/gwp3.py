"""GWP3 runs and grade, sections 2 and 3 of FROZEN_CRITERIA.md (2c67b52e51). S = OWN | SCALED.
  python3 -W ignore -B gwp3.py main S N       12 cluster and 72 galaxy runs, both footings
  python3 -W ignore -B gwp3.py after|fragile|width S N   only the footings that read WINDOW (GWP3_FOOT=canonical | alt | both)
  python3 -W ignore -B gwp3.py grade S | MUTATE    -> gwp3_grade_S.out / .json, gwp3_MUTATE.out (exit 1)
Runs lie in _external_data/gwp3. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, time; from concurrent.futures import ProcessPoolExecutor
from gwp3_lib import *; import numpy as np, gwp_grid as G, gwp_groups as GG; EE, KD = (.4, .25, .6), ("xcop", "clash"); MG = (1e9, 1e10, 1e11); LG = []; FT = tuple(os.environ.get("GWP3_FOOT", " ".join(FT)).split()); SFX = "" if len(FT) > 1 else "_" + FT[0]
def P(s=""): print(s, flush=True); LG.append(s)
def cpath(k, f, e, s, x, tau, j, tag=""): return BIG + "/cl/%s_%s_e%g_%s_x%g_t%g_j%g%s.json" % (k, f, e, s, x, tau, j, tag)
def gpath(f, M, i, s, x, tau, j, tag=""): return BIG + "/gal/%s_%.0e_%02d_%s_x%g_t%g_j%g%s.json" % (f, M, i, s, x, tau, j, tag)
def save(p, o): json.dump(o, open(p + ".tmp", "w")); os.replace(p + ".tmp", p)
def job(a):
    t = time.time(); fall(1)
    if a[0] == "c":
        _, k, f, e, s, x, tau, j, tag, more = a; p = cpath(k, f, e, s, x, tau, j, tag)
        if not os.path.exists(p): o = cluster(k if not k.startswith("group") else GG.body(int(k[-1])), f, e, SC[s, f] * x, tau, j, **more); o["sec"] = time.time() - t; save(p, o)
    else:
        _, f, M, i, s, x, tau, j, tag, more = a; p = gpath(f, M, i, s, x, tau, j, tag)
        if not os.path.exists(p): rr, R, d, g, S = galaxy(f, M, i, SC[s, f] * x, tau, j, **more); y, w, at = L.on_law(rr, R, d); save(p, dict(on=y, worst=w, at=at, R=R, rr=rr.tolist(), d=d.tolist(), sec=time.time() - t))
    return p
def cj(s, E, x=1., tau=TAU, j=.35, tag="", kinds=KD, **m): return [("c", k, f, e, s, x, tau, j, tag, m) for e in E for f in FT for k in kinds]
def gj(s, MM, x=1., tau=TAU, j=.35, tag="", **m): return [("g", f, M, i, s, x, tau, j, tag, m) for M in MM for i in range(12) for f in FT]
NB = lambda s: ([(.8, 2.), (1.2, 2.)] if s == "SCALED" else []) + [(1., 1.5), (1., 3.)]
MODE = dict(main=lambda s: cj(s, EE) + gj(s, (1e9, 1e11, 1e10)), after=lambda s: cj(s, EE, kinds=("group1", "group2")) + gj(s, (3e11,)), width=lambda s: sum([cj(s, EE[:2], x, t) + gj(s, (1e11,) if t == TAU else (1e9, 1e11), x, t) for x, t in NB(s)], []),
    fragile=lambda s: gj(s, (1e9,), tag="_x2", each=12) + cj(s, EE[:1], tag="_x2", scale=4) + gj(s, MG, j=.2) + cj(s, EE, j=.2))
ld = lambda p: json.load(open(p)); F_ = lambda v: " ".join("%+5.1f" % x for x in v); have = lambda J: all(os.path.exists(cpath(*a[1:9]) if a[0] == "c" else gpath(*a[1:9])) for a in J)
def cw(s, f, key=100., ce=.2, x=1., tau=TAU, j=.35, tag="", E=EE): return G.word(f, lambda k, e: ld(cpath(k, f, e if e in E else E[-1], s, x, tau, j, tag)), key, ce)
def ctl(f, key=100., ce=.2, j=.35): return G.word(f, lambda k, e: ld(T.BIG + "/runs/%s_%s_t0_j%g_e%g_nopush.json" % (k, f, j, e)), key, ce)
def gal(s, f, MM=MG, x=1., tau=TAU, j=.35, tag=""): q = [[ld(gpath(f, M, i, s, x, tau, j, tag)) for i in range(12)] for M in MM]; return [sum(a["on"] for a in y) for y in q], q
if __name__ == "__main__":
    md, s = sys.argv[1], (sys.argv + ["OWN"])[2]
    if md in MODE:
        assert "ALL PASS" in open(HERE + "/gwp3_check.out").read(); J = [a for a in MODE[md](s) if not have([a])]; t = time.time()
        with ProcessPoolExecutor(int(sys.argv[3])) as ex:
            for i, p in enumerate(ex.map(job, J)):
                if (i + 1) % 12 == 0: print(md, s, i + 1, "of", len(J), "%.0f s" % (time.time() - t), flush=True)
        print("done", md, s, len(J), "%.0f s" % (time.time() - t)); sys.exit()
    if md == "MUTATE":
        J = [("c", k, "canonical", .4, "OWN", 10., 2., .35, "", {}) for k in KD]
        with ProcessPoolExecutor(2) as ex: list(ex.map(job, J))
        w = G.word("canonical", lambda k, e: ld(cpath(k, "canonical", .4, "OWN", 10., 2., .35)), 100., .2); P("the switch ten times higher (history 0.4 read for all): C at 100 kpc %+.1f: %s; FITS is refused: exit %d" % (w[1][0], w[0], w[0] != "FITS")); P(END); open(HERE + "/gwp3_MUTATE.out", "w").write("\n".join(LG) + "\n"); sys.exit(int(w[0] != "FITS"))
    OUT = {}; P("%s: the switch at %s km/s today (canonical / alt), falling as H0/H(z)" % (s, " / ".join("%.1f" % SC[s, f] for f in ("canonical", "alt"))))
    for f in FT:
        c, w = ctl(f), cw(s, f); n, q = gal(s, f); gw = "HOLDS" if min(n) >= 10 else "FAILS"; wd = "NOT EVALUABLE" if c[0] != "FITS" else "WINDOW" if w[0] == "FITS" and gw == "HOLDS" else "NO WINDOW" if w[0] == "SHUT" or gw == "FAILS" else "CANNOT TELL"
        P("\n%s\n  control, no push, no loss: C at 100 kpc (histories 0.4, 0.25, 0.6) %s, at 300 kpc %s: %s" % (f, F_(c[1]), F_(c[2]), c[0])); P("  this switch:               C at 100 kpc %s, at 300 kpc %s; each way of weighing alone %s: %s" % (F_(w[1]), F_(w[2]), F_(w[3][1:3]), w[0]))
        P("  galaxies on the law, of 12, at 1e9 1e10 1e11: %s; worst miss %s dex, middle miss %s: %s" % (n, " ".join("%+.3f" % max((a["worst"] for a in y), key=abs) for y in q), " ".join("%+.3f" % float(np.median([a["worst"] for a in y])) for y in q), gw)); OUT[f] = dict(word=wd, C100=w[1], C300=w[2], alone=w[3][1:3], gal=n); fr = []
        for t, key, ce in (("weighed at 50 kpc", 50., .2), ("weighed at 150 kpc", 150., .2), ("weighed at 200 kpc", 200., .2), ("masses 20 per cent lower", "low", .2), ("stars twice as heavy", "stars", .2), ("common error 0.3", 100., .3)):
            a, b = ctl(f, key, ce), cw(s, f, key, ce); v = a[0] == "FITS"; fr += [t] * (v and b[0] != "FITS"); P("    %-26s C %s | %s: %s; control %s%s" % (t, F_(b[1]), F_(b[2]), b[0], a[0], "" if v else " (row does not count)"))
        if have([a for a in MODE["fragile"](s) if (a[1] if a[0] == "g" else a[2]) == f]):
            b = cw(s, f, tag="_x2", E=(.4,)); m = gal(s, f, (1e9,), tag="_x2")[0]; fr += ["twice the shells"] * (b[0] != "FITS" or m[0] < 10); P("    %-26s C at history 0.4: %+.1f | %+.1f: %s; galaxies at 1e9: %s of 12" % ("twice the shells", b[1][0], b[2][0], b[0], m)); m = gal(s, f, j=.2)[0]; fr += ["galaxies with sideways motion 0.2"] * (min(m) < 10); P("    galaxies with sideways motion 0.2: %s of 12" % m)
            b, a = cw(s, f, j=.2), ctl(f, j=.2); P("    clusters with sideways motion 0.2: C %s | %s: %s; control %s%s" % (F_(b[1]), F_(b[2]), b[0], a[0], "" if a[0] == "FITS" else " (row does not count)")); fr += ["clusters with sideways motion 0.2"] * (a[0] == "FITS" and b[0] != "FITS")
        if have([a for a in MODE["width"](s) if (a[1] if a[0] == "g" else a[2]) == f]):
            yes = {}
            for x, t in NB(s): b = cw(s, f, x=x, tau=t, E=EE[:2]); m = gal(s, f, (1e11,) if t == TAU else (1e9, 1e11), x, t)[0]; yes[x, t] = b[0] == "FITS" and min(m) >= 10; P("    neighbour switch x %g, tau %g: C at histories 0.4, 0.25: %s | %s: %s; galaxies %s of 12 -> %s" % (x, t, F_(b[1][:2]), F_(b[2][:2]), b[0], m, "passes" if yes[x, t] else "does not pass"))
            OUT[f]["narrow"] = not any(yes[a] for a in NB(s) if a[1] != TAU) or (s == "SCALED" and not any(yes[a] for a in NB(s) if a[1] == TAU))
        if have([a for a in MODE["after"](s) if (a[1] if a[0] == "g" else a[2]) == f]):
            for e in EE: a, b = sorted(GG.miss(f, ld(cpath("group%d" % st, f, e, s, 1., TAU, .35))["q"], st) for st in (1, 2)); y = "GROUPS AGREE" if a <= .1 and b >= -.1 else "GROUPS MISS, too %s" % ("light" if a > 0 else "heavy"); OUT[f].setdefault("groups", y); P("    groups, history %.2f: measured over model %+.3f to %+.3f dex: %s" % (e, a, b, y))
            m, qq = gal(s, f, (3e11,)); OUT[f]["large"] = "LARGE GALAXIES " + ("HOLD" if m[0] >= 10 else "FAIL"); P("    3e11 Msun: %s of 12 on the law, middle miss %+.3f dex: %s" % (m, float(np.median([a["worst"] for a in qq[0]])), OUT[f]["large"]))
        OUT[f]["fragile"] = fr; bt = [v for v in (OUT[f].get("groups", ""), OUT[f].get("large", "")) if "MISS" in v or "FAIL" in v]; P("  WORD %s, %s: %s" % (s, f, wd) + (("%s%s%s" % (", NARROW" if OUT[f].get("narrow") else "", ", FRAGILE (%s)" % "; ".join(fr) if fr else "", ", BUT " + "; ".join(bt) if bt else "")) if wd == "WINDOW" else ""))
    P("\n" + END); json.dump(OUT, open(HERE + "/gwp3_grade_%s%s.json" % (s, SFX), "w"), indent=0); open(HERE + "/gwp3_grade_%s%s.out" % (s, SFX), "w").write("\n".join(LG) + "\n")

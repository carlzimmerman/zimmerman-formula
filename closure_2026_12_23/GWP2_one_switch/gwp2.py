"""GWP2 runs and grade, sections 2 to 4 of FROZEN_CRITERIA.md (955a240dbb).
  python3 -W ignore -B gwp2.py main N        12 cluster and 72 galaxy runs, the voting setting
  python3 -W ignore -B gwp2.py after N       groups and 3e11 Msun (section 4)
  python3 -W ignore -B gwp2.py fragile N     the rows of section 3 that need runs
  python3 -W ignore -B gwp2.py width N       the four neighbours
  python3 -W ignore -B gwp2.py grade | MUTATE  -> gwp2_grade.out / .json, gwp2_MUTATE.out (exit 1)
GWP2_FOOT=alt runs and grades one footing (the follow-up is asked only of a footing that reads WINDOW). Runs lie in _external_data/gwp2. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, time; from concurrent.futures import ProcessPoolExecutor
from gwp2_lib import *; import numpy as np, gwp_grid as G, gwp_groups as GG; T, EE, KD = L.T, (.4, .25, .6), ("xcop", "clash"); MG = (1e9, 1e10, 1e11); LG = []; FT = tuple(os.environ.get("GWP2_FOOT", " ".join(FT)).split()); SFX = "" if len(FT) > 1 else "_" + FT[0]
def P(s=""): print(s, flush=True); LG.append(s)
def cpath(k, f, e, sc, tau, j, tag=""): return BIG + "/cl/%s_%s_e%g_s%g_t%g_j%g%s.json" % (k, f, e, sc, tau, j, tag)
def gpath(f, M, i, sc, tau, j, tag=""): return BIG + "/gal/%s_%.0e_%02d_s%g_t%g_j%g%s.json" % (f, M, i, sc, tau, j, tag)
def save(p, o): json.dump(o, open(p + ".tmp", "w")); os.replace(p + ".tmp", p)
def job(a):
    t = time.time()
    if a[0] == "c":
        _, k, f, e, sc, tau, j, tag, more = a; p = cpath(k, f, e, sc, tau, j, tag)
        if not os.path.exists(p): o = cluster(k if isinstance(k, str) and not k.startswith("group") else GG.body(int(k[-1])), f, e, sc, tau, j, **more); o["sec"] = time.time() - t; save(p, o)
    else:
        _, f, M, i, sc, tau, j, tag, more = a; p = gpath(f, M, i, sc, tau, j, tag)
        if not os.path.exists(p): rr, R, d, g, S = galaxy(f, M, i, sc, tau, j, **more); y, w, at = L.on_law(rr, R, d); save(p, dict(on=y, worst=w, at=at, R=R, rr=rr.tolist(), d=d.tolist(), sec=time.time() - t))
    return p
def cj(E, sc=SC, tau=TAU, j=.35, tag="", kinds=KD, **m): return [("c", k, f, e, sc, tau, j, tag, m) for e in E for f in FT for k in kinds]
def gj(MM, sc=SC, tau=TAU, j=.35, tag="", **m): return [("g", f, M, i, sc, tau, j, tag, m) for M in MM for i in range(12) for f in FT]
NB = ((200., 2.), (300., 2.), (250., 1.5), (250., 3.)); MODE = dict(main=lambda: gj((1e9,)) + cj(EE) + gj((1e11, 1e10)), after=lambda: cj(EE, kinds=("group1", "group2")) + gj((3e11,)), width=lambda: sum([cj(EE[:2], s, t) + gj((1e11,) if t == TAU else (1e9, 1e11), s, t) for s, t in NB], []),
    fragile=lambda: gj((1e9,), tag="_x2", each=12) + cj(EE[:1], tag="_x2", scale=4) + gj(MG, j=.2) + cj(EE, j=.2))
ld = lambda p: json.load(open(p))
def cw(f, key=100., ce=.2, sc=SC, tau=TAU, j=.35, tag="", E=EE):
    g = lambda k, e: ld(cpath(k, f, e if e in E else E[-1], sc, tau, j, tag)); return G.word(f, g, key, ce)
def ctl(f, key=100., ce=.2, j=.35): return G.word(f, lambda k, e: ld(T.BIG + "/runs/%s_%s_t0_j%g_e%g_nopush.json" % (k, f, j, e)), key, ce)
def gal(f, MM=MG, **k):
    q = [[ld(gpath(f, M, i, k.get("sc", SC), k.get("tau", TAU), k.get("j", .35), k.get("tag", ""))) for i in range(12)] for M in MM]; return [sum(x["on"] for x in y) for y in q], q
F_ = lambda v: " ".join("%+5.1f" % x for x in v); have = lambda J: all(os.path.exists(cpath(*a[1:8]) if a[0] == "c" else gpath(*a[1:8])) for a in J)
if __name__ == "__main__":
    md = sys.argv[1]
    if md in MODE:
        assert "ALL PASS" in open(HERE + "/gwp2_check.out").read(); J = [a for a in MODE[md]() if not have([a])]; t = time.time()
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            for i, p in enumerate(ex.map(job, J)):
                if (i + 1) % 12 == 0: print(md, i + 1, "of", len(J), "%.0f s" % (time.time() - t), flush=True)
        print("done", md, len(J), "%.0f s" % (time.time() - t)); sys.exit()
    if md == "MUTATE":
        w = {f: G.word(f, lambda k, e: cluster(k, f, .4, sc=1e7)) for f in FT[:1]}; w = w["canonical"]; P("the switch never opens (s_c 1e7, history 0.4 read for all): C at 100 kpc %+.1f: %s; FITS is refused: exit %d" % (w[1][0], w[0], w[0] != "FITS")); P(END); open(HERE + "/gwp2_MUTATE.out", "w").write("\n".join(LG) + "\n"); sys.exit(int(w[0] != "FITS"))
    OUT = {}
    for f in FT:
        c, w = ctl(f), cw(f); n, q = gal(f); gw = "HOLDS" if min(n) >= 10 else "FAILS"; wd = "NOT EVALUABLE" if c[0] != "FITS" else "WINDOW" if w[0] == "FITS" and gw == "HOLDS" else "NO WINDOW" if w[0] == "SHUT" or gw == "FAILS" else "CANNOT TELL"
        P("\n%s\n  control, no push, no loss: C at 100 kpc (histories 0.4, 0.25, 0.6) %s, at 300 kpc %s: %s" % (f, F_(c[1]), F_(c[2]), c[0])); P("  one switch at 250 km/s:    C at 100 kpc %s, at 300 kpc %s; each way of weighing alone %s: %s" % (F_(w[1]), F_(w[2]), F_(w[3][1:3]), w[0]))
        P("  galaxies on the law, of 12, at 1e9 1e10 1e11: %s; worst miss %s dex, middle miss %s: %s" % (n, " ".join("%+.3f" % max((x["worst"] for x in y), key=abs) for y in q), " ".join("%+.3f" % float(np.median([x["worst"] for x in y])) for y in q), gw)); OUT[f] = dict(word=wd, C100=w[1], C300=w[2], gal=n)
        fr = []
        for t, key, ce in (("weighed at 50 kpc", 50., .2), ("weighed at 150 kpc", 150., .2), ("weighed at 200 kpc", 200., .2), ("masses 20 per cent lower", "low", .2), ("stars twice as heavy", "stars", .2), ("common error 0.3", 100., .3)):
            a, b = ctl(f, key, ce), cw(f, key, ce); v = a[0] == "FITS"; fr += [t] * (v and b[0] != "FITS"); P("    %-26s C %s | %s: %s; control %s%s" % (t, F_(b[1]), F_(b[2]), b[0], a[0], "" if v else " (row does not count)"))
        if have(gj((1e9,), tag="_x2")) and have(cj(EE[:1], tag="_x2")): b = cw(f, tag="_x2", E=(.4,)); m = gal(f, (1e9,), tag="_x2")[0]; fr += ["twice the shells"] * (b[0] != "FITS" or m[0] < 10); P("    %-26s C at history 0.4: %+.1f | %+.1f: %s; galaxies at 1e9: %s of 12" % ("twice the shells", b[1][0], b[2][0], b[0], m))
        if have(gj(MG, j=.2)): m = gal(f, j=.2)[0]; fr += ["galaxies with sideways motion 0.2"] * (min(m) < 10); P("    galaxies with sideways motion 0.2: %s of 12" % m)
        if have(cj(EE, j=.2)): b, a = cw(f, j=.2), ctl(f, j=.2); P("    clusters with sideways motion 0.2: C %s | %s: %s; control %s%s" % (F_(b[1]), F_(b[2]), b[0], a[0], "" if a[0] == "FITS" else " (row does not count)")); fr += ["clusters with sideways motion 0.2"] * (a[0] == "FITS" and b[0] != "FITS")
        if have(MODE["width"]()):
            ok = {}
            for s, t in NB: b = cw(f, sc=s, tau=t, E=EE[:2]); MM = (1e11,) if t == TAU else (1e9, 1e11); m = gal(f, MM, sc=s, tau=t)[0]; ok[s, t] = b[0] == "FITS" and min(m) >= 10; P("    neighbour s_c %g, tau %g: C at histories 0.4, 0.25: %s | %s: %s; galaxies %s of 12 -> %s" % (s, t, F_(b[1][:2]), F_(b[2][:2]), b[0], m, "passes" if ok[s, t] else "does not pass"))
            OUT[f]["narrow"] = not (any(ok[x] for x in NB[:2]) and any(ok[x] for x in NB[2:]))
        if have(cj(EE, kinds=("group1", "group2"))):
            for e in EE: a, b = sorted(GG.miss(f, ld(cpath("group%d" % st, f, e, SC, TAU, .35))["q"], st) for st in (1, 2)); y = "GROUPS AGREE" if a <= .1 and b >= -.1 else "GROUPS MISS, too %s" % ("light" if a > 0 else "heavy"); OUT[f].setdefault("groups", y); P("    groups, history %.2f: measured over model %+.3f to %+.3f dex: %s" % (e, a, b, y))
        if have(gj((3e11,))): m, qq = gal(f, (3e11,)); OUT[f]["large"] = "LARGE GALAXIES " + ("HOLD" if m[0] >= 10 else "FAIL"); P("    3e11 Msun: %s of 12 on the law, middle miss %+.3f dex: %s" % (m, float(np.median([x["worst"] for x in qq[0]])), OUT[f]["large"]))
        OUT[f]["fragile"] = fr; P("  WORD %s: %s%s%s%s" % (f, wd, ", NARROW" if OUT[f].get("narrow") and wd == "WINDOW" else "", ", FRAGILE (%s)" % "; ".join(fr) if fr and wd == "WINDOW" else "", ", BUT " + "; ".join(x for x in (OUT[f].get("groups", ""), OUT[f].get("large", "")) if "MISS" in x or "FAIL" in x) if wd == "WINDOW" and any("MISS" in OUT[f].get(x, "") or "FAIL" in OUT[f].get(x, "") for x in ("groups", "large")) else ""))
    P("\n" + END); json.dump(OUT, open(HERE + "/gwp2_grade" + SFX + ".json", "w"), indent=0); open(HERE + "/gwp2_grade" + SFX + ".out", "w").write("\n".join(LG) + "\n")

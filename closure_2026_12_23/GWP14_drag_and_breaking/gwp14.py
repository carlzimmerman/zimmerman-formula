"""GWP14, the vote (FROZEN_CRITERIA.md section 3): drag and breaking, every meeting ends in warmth.
  python3 -W ignore -B gwp14.py main|rows|beside N [canonical alt]      python3 -W ignore -B gwp14.py grade -> gwp14_grade.out / .json
Runs lie in _external_data/gwp14. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, time; from concurrent.futures import ProcessPoolExecutor, as_completed
from gwp14_lib import *; import gwp_grid as G; HERE = os.path.dirname(os.path.abspath(__file__)); OLD3, SEENE, NEW2 = (.4, .25, .6), (.33, .5), (.3, .55); EE = OLD3 + SEENE + NEW2; KD, GR, MG = ("xcop", "clash"), ("group1", "group2"), (1e9, 1e10, 1e11, 3e11); SEEN = (6, 7, 8, 9, 10, 11); FEW = (3, 6, 9, 10); SMALL = (3, 4, 5, 8); RADII = (50., 100., 150., 200., 300., 500., 700., 1000.); LG = []
Q.RH.update({6e11: 14., 1e12: 17.}); LAW = dict(k=75., wb=900., graze=.15)
def P_(s=""): print(s, flush=True); LG.append(s)
ROW = dict(main={}, ordinary=dict(born=0.), seed=dict(seed=2), seed3=dict(seed=3), fine=dict(bins=2., half=1), klo=dict(k=50., graze=.1), khi=dict(k=112.5, graze=.225), slo=dict(graze=.225), shi=dict(graze=.1), slow=dict(wb=800.), fast=dict(wb=1000.), throw=dict(bounce=1.), kick=dict(bounce=1., kick=1.), nochain=dict(chain=0.), nobreak=dict(wb=1e9), nomeet=dict(k=0.))
NAME = dict(seed="another seed", seed3="a third seed", fine="places, nodes and steps half as wide", klo="drag 50", khi="drag 112.5", slo="size of a meeting 333", shi="size of a meeting 750", slow="w_b 800 km/s", fast="w_b 1000 km/s", throw="after a breaking the two part at random"); RR_ = tuple(NAME)
def opts(r): o = {**LAW, **ROW[r]}; half = o.pop("half", 0); return o, half
def path(a): return BIG + ("/cl/" if a[0] == "c" else "/gal/") + "_".join(("%g" % x if isinstance(x, float) else str(x)) for x in a[1:]) + ".json"
def job(a):
    p = path(a); t = time.time()
    if os.path.exists(p): return a, 0.
    kind, f, x, i, r = a; o, half = opts(r); z = galaxy(f, x, i, equal=1, **({"nodes": 2.5} if half else {}), **o) if kind == "g" else cluster(x, f, i, **({"nodes": 1.5} if half else {}), **o)
    z["sec"] = time.time() - t; json.dump(z, open(p + ".tmp", "w")); os.replace(p + ".tmp", p); return a, time.time() - t
g_ = lambda f, MM=(3e11, 1e11, 1e10, 1e9), r="main", H=range(12): [("g", f, M, i, r) for M in MM for i in H]
c_ = lambda f, kinds=KD + GR, E=EE, r="main": [("c", f, k, e, r) for e in E for k in kinds]; RE = (.4, .25)
rowset = lambda f, r: c_(f, KD, OLD3, r) + c_(f, GR, RE, r) + g_(f, (3e11,), r, FEW) + (g_(f, (1e9,), r, SMALL) if r in ("klo", "khi") else [])
def jobs(md, f):
    if md == "main": return c_(f) + g_(f) + c_(f, r="ordinary")
    if md == "rows": return [a for r in RR_ for a in rowset(f, r)]
    return c_(f, KD, OLD3, "nobreak") + c_(f, KD, OLD3, "nochain") + c_(f, KD, OLD3, "kick") + g_(f, (3e11,), "nomeet", (0, 3, 6)) + g_(f, (6e11, 1e12))
ld = lambda *a: json.load(open(path(a))); F_ = lambda v: " ".join("%+5.1f" % x for x in v); agree = lambda w: min(w) <= .1 and max(w) >= -.1; have = lambda J: all(os.path.exists(path(a)) for a in J)
def fits(f, r, E, o=None):
    """GWP1's grade at its three histories; at the others each number inside 3 errors, or (o: C of ordinary halos) no more than 0.5 farther off than ordinary halos of the same program. Also the word without that second way (GWP13's rule), and C by radius and history"""
    get = lambda k, e: ld("c", f, k, e, r); s = {(e, x): G.score(f, get("xcop", e), get("clash", e), x) for e in E for x in RADII}
    near = lambda e, x, j: abs(s[e, x][j]) < 3 or (o is not None and abs(s[e, x][j]) <= abs(o[e, x][j]) + .5); hard = lambda e, x, j: abs(s[e, x][j]) < 3
    w = G.word(f, get)[0]; one = lambda ok: "CANNOT TELL" if w == "FITS" and not all(ok(e, 100., j) for e in E if e not in OLD3 for j in (0, 1, 2)) or w == "FITS" and not all(ok(e, 300., 0) for e in E if e not in OLD3) else w; return one(near), s, one(hard)
def look(f, r="main", E=EE, EG=EE, H=range(12), MM=MG):
    gm = [[GG.miss(f, ld("c", f, k, e, r)["q"], st) for st, k in ((1, "group1"), (2, "group2"))] for e in EG]; q = {M: {i: ld("g", f, M, i, r) for i in H} for M in MM}; return fits(f, r, E, None if r == "ordinary" or E == OLD3 else fits(f, "ordinary", E)[1]), gm, q, {M: (sum(a["on"] for a in y.values()), sum(a["on"] for i, a in y.items() if i not in SEEN), len(y)) for M, y in q.items()}
def rows_(f, r):
    w, gm, q, n = look(f, r, OLD3, RE, FEW, (3e11,))
    if r in ("klo", "khi"): q[1e9] = {i: ld("g", f, 1e9, i, r) for i in SMALL}; n[1e9] = (sum(a["on"] for a in q[1e9].values()), 0, 4)
    return w, gm, q, n
def word(w, gm, n):
    """the page's word; a row runs four histories of 3e11 Msun and needs three of them"""
    low = ["galaxies of %.0e Msun, %d of %d" % (M, k[0], k[2]) + (" (%d of the 6 fresh ones)" % k[1] if k[2] == 12 else "") for M, k in n.items() if (k[0] < 10 or k[1] < 5 if k[2] == 12 else k[0] < 3)]; ga = [agree(v) for v in gm]; grp = ga[0] and any(ga[1:])
    bad = [("L" if "3e+11" in x else "X", x) for x in low] + [("L", "groups")] * (not grp) + [("X" if w[0] == "SHUT" else "L", "clusters " + w[0])] * (w[0] != "FITS")
    if not bad: return "ONE LAW CARRIES ALL THREE SIZES" + ", WEAK" * (abs(gm[0][0] - gm[0][1]) > .3 or abs(np.mean(gm[0])) > .1), []
    return ("ALL BUT ONE" if len(bad) == 1 and bad[0][0] == "L" else "FAILS"), [b[1] for b in bad]
def like(s, o):
    """said beside: where the clusters stand 3 errors or more off and more than 0.5 farther off than ordinary halos of the same program"""
    return ["history %g at %.0f kpc, %+.2f against %+.2f" % (e, x, s[e, x][0], o[e, x][0]) for e in EE for x in RADII if abs(s[e, x][0]) >= 3 and abs(s[e, x][0]) > abs(o[e, x][0]) + .5]
say = lambda v: v[0] + (" (%s)" % "; ".join(v[1]) if v[1] else ""); core = lambda v: (v[0].replace(", WEAK", ""), tuple(x.split(",")[0] for x in v[1]))
if __name__ == "__main__":
    md = sys.argv[1]; FO = [f for f in FT if f in sys.argv[2:]] or list(FT); known = all(os.path.exists(HERE + x) and "ALL PASS" in open(HERE + x).read() for x in ("/gwp14_check.out", "/gwp14_form.out"))
    if md != "grade":
        assert known; J = [a for z in zip(*[jobs(md, f) for f in FO]) for a in z if not os.path.exists(path(a))]; t = time.time(); n = 0
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            for z in as_completed([ex.submit(job, a) for a in J]):
                n += 1; a, s = z.result(); o = ld(*a); print("%3d of %d, %5.0f s | %-34s %4.0f s  %s" % (n, len(J), time.time() - t, " ".join(("%g" % x if isinstance(x, float) else str(x)) for x in a[1:]), s, ("on " if o["on"] else "OFF") + " worst %+.3f at %.0f of %.0f kpc" % (o["worst"], o["at"], o["R"]) if a[0] == "g" else "K/law at 100, 200, 300, 500 kpc " + " ".join("%.2f" % o["q"][j] for j in (1, 3, 4, 5))), flush=True)
        print("done"); sys.exit()
    OUT = {}
    for f in FO:
        co = fits(f, "ordinary", EE); w, gm, q, n = look(f); v = word(w, gm, n); known = known and G.word(f, lambda k, e: ld("c", f, k, e, "ordinary"))[0] == "FITS"; far = like(w[1], co[1]); every = max(abs(x[0]) for x in w[1].values()) < 3
        P_("\n%s: size of a meeting %g cm^2/g at 200 km/s, %g of the motion lost at each slow one (drag %g cm^2/g), w_b %g km/s" % (f, LAW["k"] / LAW["graze"], LAW["graze"], LAW["k"], LAW["wb"]))
        P_("  galaxies on the law, of 12 (of the 6 histories never run with this law at 3e11 Msun): %s; worst miss %s dex, middle miss %s" % ("; ".join("%.0e %d (%d)" % (M, *n[M][:2]) for M in MG), " ".join("%+.3f" % max((a["worst"] for a in q[M].values()), key=abs) for M in MG), " ".join("%+.3f" % float(np.median([a["worst"] for a in q[M].values()])) for M in MG)))
        P_("  off the law: %s" % ("; ".join("%.0e history %d %+.3f at %.0f of %.0f kpc" % (M, i, a["worst"], a["at"], a["R"]) for M in MG for i, a in q[M].items() if not a["on"]) or "none"))
        half = lambda a: max((abs(d) for r, d in zip(a["rr"], a["d"]) if r <= a["R"] / 2 * 1.001)); P_("  inside R/2 alone, worst miss of the twelve: %s dex; at R, middle (lowest to highest): %s" % (" ".join("%.3f" % max(half(a) for a in q[M].values()) for M in MG), "; ".join("%+.3f (%+.3f to %+.3f)" % (np.median([a["d"][-1] for a in q[M].values()]), min(a["d"][-1] for a in q[M].values()), max(a["d"][-1] for a in q[M].values())) for M in MG)))
        P_("  charge broken free inside R, middle (largest) of the twelve: %s" % "; ".join("%.0e %.3f (%.3f)" % (M, np.median([a["free"][-1] for a in q[M].values()]), max(a["free"][-1] for a in q[M].values())) for M in MG))
        P_("  clusters, C in errors (plus: too light) at histories %s, by radius: %s%s | ordinary halos of this program: %s" % (" ".join("%g" % e for e in EE), w[0], (", AT EVERY RADIUS" if every and w[0] == "FITS" else "") + " (by GWP13's rule %s)" % w[2], co[0]))
        for r in RADII: P_("    %4.0f kpc  %s   | ordinary halos  %s" % (r, F_([w[1][e, r][0] for e in EE]), F_([co[1][e, r][0] for e in EE])))
        P_("    each way of weighing alone at 100 kpc: %s" % "; ".join("%+.1f %+.1f" % w[1][e, 100.][1:3] for e in EE)); P_("    against ordinary halos, at every radius: %s" % ("no worse at any history" if not far else "worse: " + "; ".join(far)))
        go = [[GG.miss(f, ld("c", f, k, e, "ordinary")["q"], st) for st, k in ((1, "group1"), (2, "group2"))] for e in EE]; T_ = lambda G_: "; ".join("%g: %+.3f to %+.3f %s" % (e, min(a), max(a), "agree" if agree(a) else "miss") for e, a in zip(EE, G_))
        P_("  groups, measured over model, dex, no stars to stars equal to gas: %s; middle of the two bodies %s" % (T_(gm), " ".join("%+.3f" % np.mean(a) for a in gm))); P_("    ordinary halos: %s" % T_(go))
        P_("  charge still calm inside 100, 300, 700 kpc at history 0.4: %s" % "; ".join("%s %s" % (k, " ".join("%.2f" % (1 - ld("c", f, k, .4, "main")["free"][j]) for j in (0, 2, 4))) for k in KD + GR))
        sub = lambda r: rows_(f, r); b0 = word(*[x for j, x in enumerate(sub("main")) if j != 2]); fr = []; P_("  rows, held against the main runs of the same set (%s):" % say(b0))
        for r in RR_:
            if not have(rowset(f, r)): P_("    %-38s not run" % NAME[r]); continue
            w2, g2, q2, n2 = sub(r); v2 = word(w2, g2, n2); turn = core(v2) != core(b0); fr += [NAME[r]] * turn
            P_("    %-38s 3e11: %d of 4%s, at R %+.3f; C at 100 | 300 kpc %s | %s; groups %s: %s: %s" % (NAME[r], n2[3e11][0], "; 1e9: %d of 4" % n2[1e9][0] if 1e9 in n2 else "", np.median([a["d"][-1] for a in q2[3e11].values()]), F_([w2[1][e, 100.][0] for e in OLD3]), F_([w2[1][e, 300.][0] for e in OLD3]), ", ".join("%+.2f to %+.2f" % (min(a), max(a)) for a in g2), say(v2), "TURNS IT" if turn else "stands"))
        if have(jobs("beside", f)):
            nb = G.word(f, lambda k, e: ld("c", f, k, e, "nobreak")); nc = G.word(f, lambda k, e: ld("c", f, k, e, "nochain")); ki = G.word(f, lambda k, e: ld("c", f, k, e, "kick")); nm = [ld("g", f, 3e11, i, "nomeet") for i in (0, 3, 6)]; known = known and nb[0] != "FITS"
            P_("  controls: nothing ever breaks: clusters %s, C %s | %s; free charge breaks nothing: clusters %s, C %s | %s; the push's energy comes out as a kick: clusters %s, C %s | %s; nothing ever meets: 3e11 Msun %s" % (nb[0], F_(nb[1]), F_(nb[2]), nc[0], F_(nc[1]), F_(nc[2]), ki[0], F_(ki[1]), F_(ki[2]), "; ".join("history %d %s %+.2f" % (i, "on" if a["on"] else "off", a["worst"]) for i, a in zip((0, 3, 6), nm))))
            for M in (6e11, 1e12):
                y = [ld("g", f, M, i, "main") for i in range(12)]; at = lambda a, x: a["d"][int(np.argmin([abs(r - x) for r in a["rr"]]))]; P_("  beside, %.0e Msun: %d of 12 on the law, worst %+.2f; pull over the law's at 20, 50, 100 kpc, middle (lowest to highest), dex: %s; broken free inside R: middle %.2f, largest %.2f" % (M, sum(a["on"] for a in y), max((a["worst"] for a in y), key=abs), ", ".join("%+.2f (%+.2f to %+.2f)" % (np.median([at(a, x) for a in y]), min(at(a, x) for a in y), max(at(a, x) for a in y)) for x in (20., 50., 100.)), np.median([a["free"][-1] for a in y]), max(a["free"][-1] for a in y)))
        if not known: v = ("NOT EVALUABLE", [])
        OUT[f] = dict(word=v[0], why=v[1], hard=w[2], like=far, every=bool(every), C={"%g %g" % k: x[0] for k, x in w[1].items()}, ordinary={"%g %g" % k: x[0] for k, x in co[1].items()}, groups=gm, gal={"%.0e" % M: n[M] for M in MG}, fragile=fr); P_("  WORD %s: %s%s, one program" % (f, say(v), ", FRAGILE (%s)" % "; ".join(fr) if fr else ""))
    P_("\n" + END); open(HERE + "/gwp14_grade.out", "w").write("\n".join(LG) + "\n"); json.dump(OUT, open(HERE + "/gwp14_grade.json", "w"), indent=0, default=float)

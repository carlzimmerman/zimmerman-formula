"""SZE1, the vote (FROZEN_CRITERIA.md section 3).  python3 -W ignore -B sze1.py main,rows,gal N   |   sze1.py grade -> sze1_grade.out / .json
Ordinary halos, and GWP14's own numbers beside, are GWP14's stored runs (same program). Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, time; from concurrent.futures import ProcessPoolExecutor, as_completed
from sze1_lib import *; import gwp_grid as G; HERE = os.path.dirname(os.path.abspath(__file__)); OLD3 = (.4, .25, .6); EE = OLD3 + (.33, .5, .3, .55); RE = (.4, .25); KD, GR = ("xcop", "clash"), ("group1", "group2"); RADII = (50., 100., 150., 200., 300., 500., 700., 1000.); LG = []
LAW = dict(k=75., wb=900., graze=.15); FO = ("canonical", "alt")
ROW = dict(main={}, readA=dict(reading=0.), readA15=dict(reading=0., alpha=1.5), a15=dict(alpha=1.5), a24=dict(alpha=2.4), a6=dict(alpha=6.), fine=dict(bins=2., half=1), seed=dict(seed=2))
NAME = dict(readA="reading A, all that has turned belongs, alpha 3", readA15="reading A, alpha 1.5", a15="alpha 1.5", a24="alpha 2.4", a6="alpha 6", fine="places, nodes and steps half as wide", seed="another seed"); TURNS = ("a24", "fine", "seed")
def P_(s=""): print(s, flush=True); LG.append(s)
def path(a): return BIG + ("/cl/" if a[0] == "c" else "/gal/") + "_".join(("%g" % x if isinstance(x, float) else str(x)) for x in a[1:]) + ".json"
def job(a):
    p = path(a); t = time.time()
    if os.path.exists(p): return a, 0.
    kind, f, x, i, r = a; o = {**LAW, **ROW[r]}; half = o.pop("half", 0); z = galaxy(f, x, i, equal=1, **o) if kind == "g" else cluster(x, f, i, **({"nodes": 1.5} if half else {}), **o)
    z["sec"] = time.time() - t; json.dump(z, open(p + ".tmp", "w")); os.replace(p + ".tmp", p); return a, time.time() - t
c_ = lambda f, kinds, E, r: [("c", f, k, e, r) for e in E for k in kinds]
def jobs(md, f): return c_(f, KD + GR, EE, "main") if md == "main" else [a for r in NAME for a in c_(f, KD, OLD3, r) + c_(f, GR, RE, r)] if md == "rows" else [("g", f, 3e11, i, "main") for i in range(12)]
ld = lambda *a: json.load(open(path(a))); old = lambda f, k, e, r: json.load(open(BIG14 + "/cl/%s_%s_%g_%s.json" % (f, k, e, r))); have = lambda J: all(os.path.exists(path(a)) for a in J); F_ = lambda v: " ".join("%+5.1f" % x for x in v); agree = lambda w: min(w) <= .1 and max(w) >= -.1
def fits(f, get, E, o=None):
    """GWP14's grade (its function fits), with the runs handed in"""
    s = {(e, x): G.score(f, get("xcop", e), get("clash", e), x) for e in E for x in RADII}; hard = lambda e, x, j: abs(s[e, x][j]) < 3; near = lambda e, x, j: hard(e, x, j) or (o is not None and abs(s[e, x][j]) <= abs(o[e, x][j]) + .5); w = G.word(f, get)[0]
    one = lambda ok: "CANNOT TELL" if w == "FITS" and not (all(ok(e, 100., j) for e in E if e not in OLD3 for j in (0, 1, 2)) and all(ok(e, 300., 0) for e in E if e not in OLD3)) else w; return one(near), s, one(hard)
def grp(f, get, E): return [[GG.miss(f, get(k, e)["q"], st) for st, k in ((1, "group1"), (2, "group2"))] for e in E]
def word(w, gm):
    if w == "SHUT": return "THEY DO NOT"
    bad = ["clusters " + w] * (w != "FITS") + ["groups miss"] * (not (agree(gm[0]) and any(agree(v) for v in gm[1:]))); return "THEY STILL COME OUT" if not bad else "IN DOUBT (%s)" % ", ".join(bad)
if __name__ == "__main__":
    md = sys.argv[1]; known = "ALL PASS" in open(HERE + "/sze1_check.out").read() and "refused, exit 1" in open(HERE + "/sze1_MUTATE.out").read()
    if md != "grade":
        assert known; J = [a for m in md.split(",") for z in zip(*[jobs(m, f) for f in FO]) for a in z if not os.path.exists(path(a))]; t = time.time(); n = 0
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            for z in as_completed([ex.submit(job, a) for a in J]):
                n += 1; a, s = z.result(); o = ld(*a); print("%3d of %d, %5.0f s | %-34s %4.0f s  %s" % (n, len(J), time.time() - t, " ".join(("%g" % x if isinstance(x, float) else str(x)) for x in a[1:]), s, ("on " if o["on"] else "OFF") + " worst %+.3f at %.0f of %.0f kpc" % (o["worst"], o["at"], o["R"]) if a[0] == "g" else "K/law at 100, 200, 300, 500 kpc " + " ".join("%.2f" % o["q"][j] for j in (1, 3, 4, 5)) + "; free inside 100, 300, 700 " + " ".join("%.2f" % o["free"][j] for j in (0, 2, 4))), flush=True)
        print("done"); sys.exit()
    OUT = {}
    for f in FO:
        P_("\n%s: K 500 cm^2/g, q 0.15, w_b 900 km/s, alpha 3, what has come to rest belongs" % f); get = lambda k, e: ld("c", f, k, e, "main"); w0, co, _ = fits(f, lambda k, e: old(f, k, e, "ordinary"), EE); w, s, h = fits(f, get, EE, co); gm = grp(f, get, EE); w4, s4, _ = fits(f, lambda k, e: old(f, k, e, "main"), EE, co); v = word(w, gm)
        P_("  clusters, C in errors (plus: too light) at histories %s: %s (by the stricter rule %s) | GWP14, breaking for nothing: %s | ordinary halos: %s" % (" ".join("%g" % e for e in EE), w, h, w4, w0))
        for r in RADII: P_("    %4.0f kpc  %s | %s | %s" % (r, *(F_([z[e, r][0] for e in EE]) for z in (s, s4, co))))
        T_ = lambda g_: "; ".join("%g: %+.3f to %+.3f %s" % (e, min(a), max(a), "agree" if agree(a) else "miss") for e, a in zip(EE, g_)); P_("  groups, measured over model, dex: %s" % T_(gm)); P_("    GWP14: %s" % T_(grp(f, lambda k, e: old(f, k, e, "main"), EE)))
        for e in (.4, .25, .6): P_("  history %g: %s" % (e, "; ".join("%s: calm inside 100, 300, 700 kpc %s, calm mass that belongs at the end %.1e, most at one time %.1e, of the broken charge %.3f had never belonged, motion paid over price %.2f" % (k, " ".join("%.2f" % (1 - z["free"][j]) for j in (0, 2, 4)), z["nhalo"], b["nhmax"], b["unb"] / max(b["unb"] + b["bbr"], 1), z["paidm"] / max(z["cost"], 1)) for k in KD + GR for z, b in [(get(k, e), json.load(open(BIG + "/beside/%s_%s_%g.json" % (f, k, e))))])))
        fr = []; b0 = word(G.word(f, get)[0], grp(f, get, RE)); P_("  rows, held against the main runs of the same set (%s):" % b0)
        for r in NAME:
            if not have(c_(f, KD, OLD3, r) + c_(f, GR, RE, r)): P_("    %-46s not run" % NAME[r]); continue
            g2 = lambda k, e: ld("c", f, k, e, r); w2 = G.word(f, g2); gg = grp(f, g2, RE); v2 = word(w2[0], gg); turn = v2 != b0; fr += [NAME[r]] * (turn and r in TURNS); P_("    %-46s C at 100 | 300 kpc %s | %s; groups %s: %s%s" % (NAME[r], F_(w2[1]), F_(w2[2]), ", ".join("%+.2f to %+.2f" % (min(a), max(a)) for a in gg), v2, " TURNS IT" if turn else ""))
        if have(jobs("gal", f)): y = [ld(*a) for a in jobs("gal", f)]; P_("  beside, 3e11 Msun: %d of 12 on the law, worst %+.3f; broken inside R, middle %.3f, largest %.3f" % (sum(a["on"] for a in y), max((a["worst"] for a in y), key=abs), np.median([a["free"][-1] for a in y]), max(a["free"][-1] for a in y)))
        if not known: v = "NOT EVALUABLE"
        OUT[f] = dict(word=v, fragile=fr, clusters=w, hard=h, groups=gm, C={"%g %g" % k: x[0] for k, x in s.items()}); P_("  WORD %s: %s%s, one program" % (f, v, ", FRAGILE (%s)" % "; ".join(fr) if fr else ""))
    P_("\n" + END); open(HERE + "/sze1_grade.out", "w").write("\n".join(LG) + "\n"); json.dump(OUT, open(HERE + "/sze1_grade.json", "w"), indent=0, default=float)

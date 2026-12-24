"""GWP13, the vote (FROZEN_CRITERIA.md section 3): one rate, one speed.
  python3 -W ignore -B gwp13.py main|rows|beside N [canonical alt]      python3 -W ignore -B gwp13.py grade -> gwp13_grade.out / .json
Runs lie in _external_data/gwp13. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, time; from concurrent.futures import ProcessPoolExecutor, as_completed
from gwp13_lib import *; import gwp_grid as G; HERE = os.path.dirname(os.path.abspath(__file__)); OLD3, NEW2 = (.4, .25, .6), (.33, .5); EE = OLD3 + NEW2; KD, GR, MG = ("xcop", "clash"), ("group1", "group2"), (1e9, 1e10, 1e11, 3e11); SEEN = (6, 9, 11); RADII = (50., 100., 150., 200., 300., 500., 700., 1000.); LG = []
Q.RH.update({6e11: 14., 1e12: 17.})
def P_(s=""): print(s, flush=True); LG.append(s)
SET = dict(canonical=dict(k=200., wb=800.), alt=dict(k=200., wb=800.))
ROW = dict(main={}, seed=dict(seed=2), seed3=dict(seed=3), fine=dict(bins=2., half=1), k140=dict(k=140.), k280=dict(k=280.), slow=dict(wb=750.), fast=dict(wb=850.), rest=dict(rest=.3), nochain=dict(chain=0.), nobreak=dict(wb=1e9), nomeet=dict(k=0.))
NAME = dict(seed="another seed", seed3="a third seed", fine="places, nodes and steps half as wide", k140="k 140", k280="k 280", slow="w_b 750 km/s", fast="w_b 850 km/s", rest="0.3 of the speed given back"); RR_ = tuple(NAME)
def opts(f, r): o = {**SET[f], **ROW[r]}; half = o.pop("half", 0); return o, half
def path(a): return BIG + ("/cl/" if a[0] == "c" else "/gal/") + "_".join(("%g" % x if isinstance(x, float) else str(x)) for x in a[1:]) + ".json"
def job(a):
    p = path(a); t = time.time()
    if os.path.exists(p): return a, 0.
    kind, f, x, i, r = a; o, half = opts(f, r); z = galaxy(f, x, i, equal=1, **({"nodes": 2.5} if half else {}), **o) if kind == "g" else cluster(x, f, i, **({"nodes": 1.5} if half else {}), **o)
    z["sec"] = time.time() - t; json.dump(z, open(p + ".tmp", "w")); os.replace(p + ".tmp", p); return a, time.time() - t
g_ = lambda f, MM=(3e11, 1e11, 1e10, 1e9), r="main", H=range(12): [("g", f, M, i, r) for M in MM for i in H]
c_ = lambda f, kinds=KD + GR, E=EE, r="main": [("c", f, k, e, r) for e in E for k in kinds]; RE = (.4, .25)
def jobs(md, f):
    if md == "main": return c_(f) + g_(f)
    if md == "rows": return [a for r in RR_ for a in c_(f, E=RE, r=r) + g_(f, (3e11,), r)]
    return c_(f, KD, OLD3, "nobreak") + c_(f, KD, OLD3, "nochain") + g_(f, (3e11,), "nomeet", (0, 3, 6)) + g_(f, (6e11, 1e12))
ld = lambda *a: json.load(open(path(a))); F_ = lambda v: " ".join("%+5.1f" % x for x in v); agree = lambda w: min(w) <= .1 and max(w) >= -.1; have = lambda J: all(os.path.exists(path(a)) for a in J); npush = lambda f, k, e: json.load(open(T.BIG + "/runs/%s_%s_t0_j0.35_e%g_nopush.json" % (k, f, e)))
def fits(f, get, E):
    """GWP1's grade at its three histories (those of E alone for a row), and at the fresh ones each number inside 3; C by radius and history"""
    s = {(e, r): G.score(f, get("xcop", e), get("clash", e), r) for e in E for r in RADII}; ok = {e: abs(s[e, 100.][0]) < 3 and abs(s[e, 100.][1]) < 3 and abs(s[e, 100.][2]) < 3 and abs(s[e, 300.][0]) < 3 for e in E}
    w = G.word(f, lambda k, e: get(k, e if e in E else E[0]))[0]; fresh = [e for e in E if e in NEW2]; w = "CANNOT TELL" if w == "FITS" and not all(ok[e] for e in fresh) else w; return w, s, ok, w == "FITS" and max(abs(x[0]) for x in s.values()) < 3
def look(f, r="main", MM=MG, E=EE):
    w = fits(f, lambda k, e: ld("c", f, k, e, r), E); gm = [[GG.miss(f, ld("c", f, k, e, r)["q"], st) for st, k in ((1, "group1"), (2, "group2"))] for e in E]; q = {M: [ld("g", f, M, i, r) for i in range(12)] for M in MM}
    return w, gm, q, {M: (sum(a["on"] for a in y), sum(a["on"] for i, a in enumerate(y) if i not in SEEN)) for M, y in q.items()}
def word(w, gm, n):
    """the page's word"""
    low = ["galaxies of %.0e Msun, %d of 12 (%d of the 9 fresh ones)" % (M, *k) for M, k in n.items() if k[0] < 10 or k[1] < 7]; ga = [agree(v) for v in gm]; grp = ga[0] and any(ga[1:])
    bad = [("L" if "3e+11" in x else "X", x) for x in low] + [("L", "groups")] * (not grp) + [("X" if w[0] == "SHUT" else "L", "clusters " + w[0])] * (w[0] != "FITS")
    if not bad: return "ONE LAW CARRIES ALL THREE SIZES" + ", WEAK" * (abs(gm[0][0] - gm[0][1]) > .3 or abs(np.mean(gm[0])) > .1), []
    return ("ALL BUT ONE" if len(bad) == 1 and bad[0][0] == "L" else "FAILS"), [b[1] for b in bad]
say = lambda v: v[0] + (" (%s)" % "; ".join(v[1]) if v[1] else ""); core = lambda v: (v[0].replace(", WEAK", ""), tuple(x.split(",")[0] for x in v[1]))
if __name__ == "__main__":
    md = sys.argv[1]; FO = [f for f in FT if f in sys.argv[2:]] or list(FT); known = all(os.path.exists(HERE + x) and "ALL PASS" in open(HERE + x).read() for x in ("/gwp13_check.out", "/gwp13_form.out"))
    if md != "grade":
        assert known; J = [a for z in zip(*[jobs(md, f) for f in FO]) for a in z if not os.path.exists(path(a))]; t = time.time(); n = 0
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            for z in as_completed([ex.submit(job, a) for a in J]):
                n += 1; a, s = z.result(); o = ld(*a); print("%3d of %d, %5.0f s | %-34s %4.0f s  %s" % (n, len(J), time.time() - t, " ".join(("%g" % x if isinstance(x, float) else str(x)) for x in a[1:]), s, ("on " if o["on"] else "OFF") + " worst %+.3f at %.0f of %.0f kpc" % (o["worst"], o["at"], o["R"]) if a[0] == "g" else "K/law at 100, 200, 300, 500 kpc " + " ".join("%.2f" % o["q"][j] for j in (1, 3, 4, 5))), flush=True)
        print("done"); sys.exit()
    OUT = {}
    for f in FO:
        c = G.word(f, lambda k, e: npush(f, k, e)); w, gm, q, n = look(f); v = word(w, gm, n); known = known and c[0] == "FITS"
        P_("\n%s: k %g cm^2/g at 200 km/s, w_b %g km/s" % (f, SET[f]["k"], SET[f]["wb"]))
        P_("  galaxies on the law, of 12 (of the 9 histories never run with this law at 3e11 Msun): %s; worst miss %s dex, middle miss %s" % ("; ".join("%.0e %d (%d)" % (M, *n[M]) for M in MG), " ".join("%+.3f" % max((a["worst"] for a in q[M]), key=abs) for M in MG), " ".join("%+.3f" % float(np.median([a["worst"] for a in q[M]])) for M in MG)))
        P_("  off the law: %s" % ("; ".join("%.0e history %d %+.3f at %.0f of %.0f kpc" % (M, i, a["worst"], a["at"], a["R"]) for M in MG for i, a in enumerate(q[M]) if not a["on"]) or "none"))
        half = lambda a: max((abs(d) for r, d in zip(a["rr"], a["d"]) if r <= a["R"] / 2 * 1.001)); P_("  inside R/2 alone, worst miss of the twelve: %s dex; at R, middle (lowest to highest): %s" % (" ".join("%.3f" % max(half(a) for a in q[M]) for M in MG), "; ".join("%+.3f (%+.3f to %+.3f)" % (np.median([a["d"][-1] for a in q[M]]), min(a["d"][-1] for a in q[M]), max(a["d"][-1] for a in q[M])) for M in MG)))
        P_("  charge broken free inside R, middle (largest) of the twelve: %s" % "; ".join("%.0e %.3f (%.3f)" % (M, np.median([a["free"][-1] for a in q[M]]), max(a["free"][-1] for a in q[M])) for M in MG))
        P_("  clusters, C in errors (plus: too light) at histories %s, by radius: %s%s" % (" ".join("%g" % e for e in EE), w[0], ", AT EVERY RADIUS" if w[3] else ""))
        for r in RADII: P_("    %4.0f kpc  %s   | ordinary halos, histories 0.4 0.25 0.6  %s" % (r, F_([w[1][e, r][0] for e in EE]), F_([G.score(f, npush(f, "xcop", e), npush(f, "clash", e), r)[0] for e in OLD3])))
        P_("    each way of weighing alone at 100 kpc: %s; ordinary halos by GWP1's grade: %s" % ("; ".join("%+.1f %+.1f" % w[1][e, 100.][1:3] for e in EE), c[0]))
        P_("  groups, measured over model, dex, no stars to stars equal to gas: %s; middle of the two bodies %s" % ("; ".join("%g: %+.3f to %+.3f %s" % (e, min(a), max(a), "agree" if agree(a) else "miss") for e, a in zip(EE, gm)), " ".join("%+.3f" % np.mean(a) for a in gm)))
        P_("  charge still calm inside 100, 300, 700 kpc at history 0.4: %s" % "; ".join("%s %s" % (k, " ".join("%.2f" % (1 - ld("c", f, k, .4, "main")["free"][j]) for j in (0, 2, 4))) for k in KD + GR))
        b0 = word(*[x for j, x in enumerate(look(f, "main", (3e11,), RE)) if j != 2]); fr = []; P_("  rows, held against the main runs of the same set (%s):" % say(b0))
        for r in RR_:
            if not have(g_(f, (3e11,), r) + c_(f, E=RE, r=r)): P_("    %-38s not run" % NAME[r]); continue
            w2, g2, q2, n2 = look(f, r, (3e11,), RE); v2 = word(w2, g2, n2); turn = core(v2) != core(b0); fr += [NAME[r]] * turn
            P_("    %-38s 3e11: %d (%d), at R %+.3f; C at 100 | 300 kpc %s | %s; groups %s: %s: %s" % (NAME[r], *n2[3e11], np.median([a["d"][-1] for a in q2[3e11]]), F_([w2[1][e, 100.][0] for e in RE]), F_([w2[1][e, 300.][0] for e in RE]), ", ".join("%+.2f to %+.2f" % (min(a), max(a)) for a in g2), say(v2), "TURNS IT" if turn else "stands"))
        if have(jobs("beside", f)):
            nb = G.word(f, lambda k, e: ld("c", f, k, e, "nobreak")); nc = G.word(f, lambda k, e: ld("c", f, k, e, "nochain")); nm = [ld("g", f, 3e11, i, "nomeet") for i in (0, 3, 6)]; known = known and nb[0] != "FITS"
            P_("  controls: nothing ever breaks: clusters %s, C %s | %s; free charge breaks nothing: clusters %s, C %s | %s; nothing ever meets: 3e11 Msun %s" % (nb[0], F_(nb[1]), F_(nb[2]), nc[0], F_(nc[1]), F_(nc[2]), "; ".join("history %d %s %+.2f" % (i, "on" if a["on"] else "off", a["worst"]) for i, a in zip((0, 3, 6), nm))))
            for M in (6e11, 1e12):
                y = [ld("g", f, M, i, "main") for i in range(12)]; at = lambda a, x: a["d"][int(np.argmin([abs(r - x) for r in a["rr"]]))]; P_("  beside, %.0e Msun: %d of 12 on the law, worst %+.2f; pull over the law's at 20, 50, 100 kpc, middle (lowest to highest), dex: %s; broken free inside R: middle %.2f, largest %.2f" % (M, sum(a["on"] for a in y), max((a["worst"] for a in y), key=abs), ", ".join("%+.2f (%+.2f to %+.2f)" % (np.median([at(a, x) for a in y]), min(at(a, x) for a in y), max(at(a, x) for a in y)) for x in (20., 50., 100.)), np.median([a["free"][-1] for a in y]), max(a["free"][-1] for a in y)))
        if not known: v = ("NOT EVALUABLE", [])
        OUT[f] = dict(word=v[0], why=v[1], every=bool(w[3]), C={"%g %g" % k: x[0] for k, x in w[1].items()}, groups=gm, gal={"%.0e" % M: n[M] for M in MG}, fragile=fr); P_("  WORD %s: %s%s, one program" % (f, say(v), ", FRAGILE (%s)" % "; ".join(fr) if fr else ""))
    P_("\n" + END); open(HERE + "/gwp13_grade.out", "w").write("\n".join(LG) + "\n"); json.dump(OUT, open(HERE + "/gwp13_grade.json", "w"), indent=0, default=float)

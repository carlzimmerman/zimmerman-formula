"""GWP12, the vote (FROZEN_CRITERIA.md section 3): one law of meetings for galaxies, groups and clusters.
  python3 -W ignore -B gwp12.py main|rows|beside N [canonical alt]      python3 -W ignore -B gwp12.py grade -> gwp12_grade.out / .json
Runs lie in _external_data/gwp12. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, time; from concurrent.futures import ProcessPoolExecutor, as_completed
from gwp12_lib import *; import gwp_grid as G; EE, KD, GR, MG = (.4, .25, .6), ("xcop", "clash"), ("group1", "group2"), (1e9, 1e10, 1e11, 3e11); SEEN = (0, 3, 6); LG = []
def P(s=""): print(s, flush=True); LG.append(s)
SET = dict(canonical=dict(k=50., wb=800.), alt=dict(k=50., wb=900.))
ROW = dict(main={}, seed=dict(seed=2), fine=dict(bins=2., half=1), k35=dict(k=35.), k70=dict(k=70.), slow=dict(dwb=-50.), fast=dict(dwb=50.), rest=dict(rest=.3), chain=dict(chain=1.), nobreak=dict(wb=1e9), nomeet=dict(k=0.))
NAME = dict(seed="another seed", fine="places, nodes and steps half as wide", k35="k 35", k70="k 70", slow="w_b 50 km/s lower", fast="w_b 50 km/s higher", rest="0.3 of the speed given back", chain="free charge breaks calm charge", nobreak="no breaking (control)", nomeet="no meetings (control)")
def opts(f, r):
    o = {**SET[f], **ROW[r]}; o["wb"] += o.pop("dwb", 0.); half = o.pop("half", 0); return o, half
def path(a): return BIG + ("/cl/" if a[0] == "c" else "/gal/") + "_".join(("%g" % x if isinstance(x, float) else str(x)) for x in a[1:]) + ".json"
def central(st, body):
    """the group's body with a galaxy of 3e11 Msun of stars in its middle"""
    B = dict(body(st)); B["m"] = [x + 3e11 for x in B["m"]]; B["Mt"] = B["Mt"] + 3e11; return B
def job(a):
    p = path(a); t = time.time()
    if os.path.exists(p): return a, 0.
    kind, f, x, i, r = a; o, half = opts(f, r)
    if kind == "g": z = galaxy(f, x, i, equal=1, **({"nodes": 2.5} if half else {}), **o)
    else:
        body = GG.body
        if x.endswith("c"): GG.body = lambda st: central(st, body)
        try: z = cluster(x[:6] if x.startswith("group") else x, f, i, **({"nodes": 1.5} if half else {}), **o)
        finally: GG.body = body
    z["sec"] = time.time() - t; json.dump(z, open(p + ".tmp", "w")); os.replace(p + ".tmp", p); return a, time.time() - t
g_ = lambda f, MM=(3e11, 1e11, 1e10, 1e9), r="main", H=range(12): [("g", f, M, i, r) for M in MM for i in H]
c_ = lambda f, kinds=KD + GR, E=EE, r="main": [("c", f, k, e, r) for e in E for k in kinds]
RR_ = ("seed", "fine", "k35", "k70", "slow", "fast", "rest", "chain")
def jobs(md, f):
    if md == "main": return c_(f) + g_(f)
    if md == "rows": return [a for r in RR_ for a in c_(f, KD + GR, (.4,), r) + g_(f, (3e11,), r)]
    return c_(f, KD, EE, "nobreak") + g_(f, (3e11,), "nomeet", SEEN) + g_(f, (1e12,)) + c_(f, ("group1c", "group2c"), (.4,))
ld = lambda *a: json.load(open(path(a))); F_ = lambda v: " ".join("%+5.1f" % x for x in v); agree = lambda w: min(w) <= .1 and max(w) >= -.1; have = lambda J: all(os.path.exists(path(a)) for a in J)
def ctl(f): return G.word(f, lambda k, e: json.load(open(T.BIG + "/runs/%s_%s_t0_j0.35_e%g_nopush.json" % (k, f, e))))
def look(f, r="main", MM=MG, E=EE):
    w = G.word(f, lambda k, e: ld("c", f, k, e if e in E else E[0], r)); gm = [[GG.miss(f, ld("c", f, k, e, r)["q"], st) for st, k in ((1, "group1"), (2, "group2"))] for e in E]; q = {M: [ld("g", f, M, i, r) for i in range(12)] for M in MM}
    n = {M: (sum(a["on"] for a in y), sum(a["on"] for i, a in enumerate(y) if i not in SEEN)) for M, y in q.items()}; return w, gm, q, n
def word(w, gm, n, full=1):
    """the page's word. full=0: a row's set (3e11 Msun and history 0.4 alone)"""
    low = ["galaxies of %.0e Msun, %d of 12 (%d of the 9 new ones)" % (M, *k) for M, k in n.items() if k[0] < 10 or k[1] < 7]; ga = [agree(v) for v in gm]; grp = ga[0] and (any(ga[1:]) if full else 1)
    bad = [("L" if "3e+11" in x else "X", x) for x in low] + [("L", "groups")] * (not grp) + [("X" if w[0] == "SHUT" else "L", "clusters " + w[0])] * (w[0] != "FITS")
    if not bad: return "ONE LAW CARRIES ALL THREE SIZES" + ", WEAK" * (abs(gm[0][0] - gm[0][1]) > .3 or abs(np.mean(gm[0])) > .1), []
    return ("ALL BUT ONE" if len(bad) == 1 and bad[0][0] == "L" else "FAILS"), [b[1] for b in bad]
say = lambda v: v[0] + (" (%s)" % "; ".join(v[1]) if v[1] else "")
if __name__ == "__main__":
    md = sys.argv[1]; FO = [f for f in FT if f in sys.argv[2:]] or list(FT); known = os.path.exists(HERE + "/gwp12_check.out") and "ALL PASS" in open(HERE + "/gwp12_check.out").read() and "ALL PASS" in open(HERE + "/gwp12_form.out").read()
    if md != "grade":
        assert known; J = [a for z in zip(*[jobs(md, f) for f in FO]) for a in z if not os.path.exists(path(a))]; t = time.time(); n = 0
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            for z in as_completed([ex.submit(job, a) for a in J]):
                n += 1; a, s = z.result(); o = ld(*a); print("%3d of %d, %5.0f s | %-34s %4.0f s  %s" % (n, len(J), time.time() - t, " ".join(("%g" % x if isinstance(x, float) else str(x)) for x in a[1:]), s, ("on " if o["on"] else "OFF") + " worst %+.3f at %.0f kpc" % (o["worst"], o["at"]) if a[0] == "g" else "K/law at 100, 200, 300 kpc " + " ".join("%.2f" % o["q"][j] for j in (1, 3, 4))), flush=True)
        print("done"); sys.exit()
    OUT = {}
    for f in FO:
        c = ctl(f); w, gm, q, n = look(f); v = word(w, gm, n); known = known and c[0] == "FITS"
        P("\n%s: k %g cm^2/g, w_b %g km/s" % (f, SET[f]["k"], SET[f]["wb"]))
        P("  galaxies on the law, of 12 (of the 9 histories never run before): %s; worst miss %s dex, middle miss %s" % ("; ".join("%.0e %d (%d)" % (M, *n[M]) for M in MG), " ".join("%+.3f" % max((a["worst"] for a in q[M]), key=abs) for M in MG), " ".join("%+.3f" % float(np.median([a["worst"] for a in q[M]])) for M in MG)))
        P("  off the law: %s" % ("; ".join("%.0e history %d %+.3f at %.0f of %.0f kpc" % (M, i, a["worst"], a["at"], a["R"]) for M in MG for i, a in enumerate(q[M]) if not a["on"]) or "none"))
        P("  charge broken free inside R, middle (largest) of the twelve: %s" % "; ".join("%.0e %.3f (%.3f)" % (M, np.median([a["free"][-1] for a in q[M]]), max(a["free"][-1] for a in q[M])) for M in MG))
        P("  clusters: C at 100 kpc (histories 0.4, 0.25, 0.6) %s, at 300 kpc %s; each way of weighing alone %s: %s   (ordinary halos %s)" % (F_(w[1]), F_(w[2]), F_(w[3][1:3]), w[0], c[0]))
        P("  groups, measured over model, dex, no stars to stars equal to gas: %s; middle of the two bodies %s" % ("; ".join("%+.3f to %+.3f %s" % (min(a), max(a), "agree" if agree(a) else "miss") for a in gm), " ".join("%+.3f" % np.mean(a) for a in gm)))
        P("  charge still calm inside 100, 300, 700 kpc at history 0.4: %s" % "; ".join("%s %s" % (k, " ".join("%.2f" % (1 - ld("c", f, k, .4, "main")["free"][j]) for j in (0, 2, 4))) for k in KD + GR))
        b0 = word(*[x for j, x in enumerate(look(f, "main", (3e11,), (.4,))) if j != 2], full=0); fr = []; P("  rows, held against the main runs of the same set (%s):" % say(b0))
        for r in RR_:
            if not have(g_(f, (3e11,), r) + c_(f, KD + GR, (.4,), r)): P("    %-40s not run" % NAME[r]); continue
            w2, g2, q2, n2 = look(f, r, (3e11,), (.4,)); v2 = word(w2, g2, n2, full=0); turn = v2[0].replace(", WEAK", "") != b0[0].replace(", WEAK", ""); fr += [NAME[r]] * turn
            P("    %-40s 3e11: %d (%d); C %+.1f | %+.1f, each way alone %+.1f %+.1f, %s; groups %+.3f to %+.3f: %s: %s" % (NAME[r], *n2[3e11], w2[1][0], w2[2][0], w2[3][1], w2[3][2], w2[0], min(g2[0]), max(g2[0]), say(v2), "TURNS IT" if turn else "stands"))
        if have(jobs("beside", f)):
            nb = G.word(f, lambda k, e: ld("c", f, k, e, "nobreak")); nm = [ld("g", f, 3e11, i, "nomeet") for i in SEEN]; P("  controls: nothing ever breaks: clusters %s, C %s | %s; nothing ever meets: 3e11 Msun %s" % (nb[0], F_(nb[1]), F_(nb[2]), "; ".join("history %d %s %+.2f" % (i, "on" if a["on"] else "off", a["worst"]) for i, a in zip(SEEN, nm)))); known = known and nb[0] != "FITS"
            y = [ld("g", f, 1e12, i, "main") for i in range(12)]; P("  beside, 1e12 Msun: %d of 12 on the law, worst %+.2f, middle %+.3f; broken free inside R: middle %.2f, largest %.2f" % (sum(a["on"] for a in y), max((a["worst"] for a in y), key=abs), float(np.median([a["worst"] for a in y])), np.median([a["free"][-1] for a in y]), max(a["free"][-1] for a in y)))
            P("  beside, groups with a central galaxy of 3e11 Msun of stars: K over the law's at 100, 150, 200, 300 kpc %s; without it %s" % ("; ".join(" ".join("%.2f" % x for x in ld("c", f, k + "c", .4, "main")["q"][1:5]) for k in GR), "; ".join(" ".join("%.2f" % x for x in ld("c", f, k, .4, "main")["q"][1:5]) for k in GR)))
        if not known: v = ("NOT EVALUABLE", [])
        OUT[f] = dict(word=v[0], why=v[1], C100=w[1], C300=w[2], ways=w[3], groups=gm, gal={"%.0e" % M: n[M] for M in MG}, fragile=fr); P("  WORD %s: %s%s, one program" % (f, say(v), ", FRAGILE (%s)" % "; ".join(fr) if fr else ""))
    P("\n" + END); json.dump(OUT, open(HERE + "/gwp12_grade.json", "w"), indent=0); open(HERE + "/gwp12_grade.out", "w").write("\n".join(LG) + "\n")

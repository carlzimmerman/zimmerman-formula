"""GWP7 amendment A1: everything on (GWP6's whole action and GWP5's exchange in one program) at two settings per footing. OWN: x = 1/root 2. NEAR: the setting nearest to good in step A.
  python3 -W ignore -B gwp7.py main|rows OWN|NEAR N [canonical alt]
  python3 -W ignore -B gwp7.py grade OWN|NEAR                 -> gwp7_grade_OWN.out / .json
Runs lie in _external_data/gwp7. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, time; from concurrent.futures import ProcessPoolExecutor
from gwp7_lib import *; import gwp_grid as G; EE, KD, GR, MG = (.4, .25, .6), ("xcop", "clash"), ("group1", "group2"), (1e9, 1e10, 1e11, 3e11); LG = []
def P(s=""): print(s, flush=True); LG.append(s)
WHAT = "NEAR" if "NEAR" in sys.argv else "OWN"; CHO = dict(OWN=dict(canonical=.7071, alt=.7071), NEAR=dict(canonical=.577, alt=.5))[WHAT]; XV = lambda x: 1 / math.sqrt(2) if x == .7071 else x
def path(a): return BIG + ("/cl/" if a[0] == "c" else "/gal/") + "_".join(("%g" % x if isinstance(x, float) else str(x)) for x in a[1:]) + ".json"
def job(a):
    p = path(a); t = time.time()
    if not os.path.exists(p): o = cluster(a[3], a[1], a[4], XV(a[2]), nodes=a[5], seed=a[6]) if a[0] == "c" else galaxy(a[1], a[3], a[4], XV(a[2]), nodes=a[5], seed=a[6]); o["sec"] = time.time() - t; json.dump(o, open(p + ".tmp", "w")); os.replace(p + ".tmp", p)
    return p
c_ = lambda f, x, kinds=GR + KD, E=EE, h=3., s=1: [("c", f, x, k, e, h, s) for k in kinds for e in E]
g_ = lambda f, x, MM=(1e11, 3e11, 1e10, 1e9), h=5., s=1: [("g", f, x, M, i, h, s) for M in MM for i in range(12)]
MODE = dict(main=lambda f, x: c_(f, x) + g_(f, x), rows=lambda f, x: c_(f, x, KD, (.4,), s=2) + c_(f, x, KD, (.4,), h=8.) + g_(f, x, (1e11,), s=2) + g_(f, x, (1e11,), h=8.))
ld = lambda *a: json.load(open(path(a))); F_ = lambda v: " ".join("%+5.1f" % x for x in v); have = lambda J: all(os.path.exists(path(a)) for a in J)
def ctl(f): return G.word(f, lambda k, e: json.load(open(T.BIG + "/runs/%s_%s_t0_j0.35_e%g_nopush.json" % (k, f, e))))
def ctlg(f):
    v = []
    for e in EE:
        w = []
        for st in (1, 2): o = json.load(open(W4.BIG + "/fo/ctl_group%d_e%g.json" % (st, e))); a = T.A0[f] / T.A0["canonical"]; K, b = np.array(o["K"]) / a, np.array(o["b"]) / a; w.append(GG.miss(f, K / T.KL(b), st))
        v.append(agree(w))
    return v
agree = lambda w: min(w) <= .1 and max(w) >= -.1
def look(f, x, MM=MG, E=EE, hc=3., h=5., s=1, grp=True):
    """groups, clusters, galaxies by the page's lines; with one history, that history alone"""
    gm = [[GG.miss(f, ld("c", f, x, k, e, hc, s)["q"], st) for st, k in ((1, "group1"), (2, "group2"))] for e in E] if grp else []; ga = [agree(w) for w in gm]; w = G.word(f, lambda k, e: ld("c", f, x, k, e if e in E else E[0], hc, s)); q = [[ld("g", f, x, M, i, h, s) for i in range(12)] for M in MM]; n = [sum(a["on"] for a in y) for y in q]
    bad = ["clusters SHUT"] * (w[0] == "SHUT") + ["galaxies of %.0e Msun, %d of 12" % (M, k) for M, k in zip(MM, n) if k < 10 and M < 2e11]; but = ["GROUPS MISS"] * (grp and not (ga[0] and any(ga[1:]))) + ["LARGE GALAXIES FAIL, %d of 12" % n[-1]] * (MM[-1] > 2e11 and n[-1] < 10)
    return bad, w, gm, ga, q, n, but
if __name__ == "__main__":
    md, FO = sys.argv[1], [f for f in FT if f in sys.argv[2:]] or list(FT); FO = [f for f in FO if CHO.get(f)]
    if md in MODE:
        assert "ALL PASS" in open(HERE + "/gwp7_check.out").read(); J = [a for z in zip(*[MODE[md](f, CHO[f]) for f in FO]) for a in z if not os.path.exists(path(a))]; t = time.time()
        with ProcessPoolExecutor(int(sys.argv[3])) as ex:
            for i, p in enumerate(ex.map(job, J)):
                if (i + 1) % 12 == 0: print(md, i + 1, "of", len(J), "%.0f s" % (time.time() - t), flush=True)
        print("done", md, len(J), "%.0f s" % (time.time() - t)); sys.exit()
    OUT = {}; known = "ALL PASS" in open(HERE + "/gwp7_check.out").read()
    for f in FT:
        x = CHO[f]; c, cg = ctl(f), ctlg(f); bad, w, gm, ga, q, n, but = look(f, x); fine_ = known and c[0] == "FITS" and cg[0] and any(cg[1:]); wd = "NOT EVALUABLE" if not fine_ else "SOMETHING BREAKS (%s)" % "; ".join(bad) if bad else "EVERYTHING ON HOLDS" if w[0] == "FITS" else "CANNOT TELL"
        P("\n%s, %s: x = %.4f, the switch at %.1f km/s today, thrown at %.1f, both falling as H0/H(z); the whole action and the exchange on" % (f, WHAT, XV(x), XV(x) * VS[f], math.sqrt(3) * XV(x) * VS[f]))
        P("  clusters: C at 100 kpc (histories 0.4, 0.25, 0.6) %s, at 300 kpc %s; each way of weighing alone %s: %s   (control %s)" % (F_(w[1]), F_(w[2]), F_(w[3][1:3]), w[0], c[0]))
        P("  groups, measured over model, dex, no stars to stars equal to gas: %s   (ordinary halos: %s); middle of the two bodies %s" % ("; ".join("%+.3f to %+.3f %s" % (min(a), max(a), "agree" if b else "miss") for a, b in zip(gm, ga)), " ".join("agree" if a else "miss" for a in cg), " ".join("%+.3f" % np.mean(a) for a in gm)))
        P("  galaxies on the law, of 12, at 1e9 1e10 1e11 3e11: %s; worst miss %s dex, middle miss %s" % (n, " ".join("%+.3f" % max((a["worst"] for a in y), key=abs) for y in q), " ".join("%+.3f" % float(np.median([a["worst"] for a in y])) for y in q)))
        for M, y in zip(MG, q): P("    %.0e Msun: of the charge inside R thrown at least once, middle (largest) %.3f (%.3f); thrown out of R, over the charge inside it %.3f (%.3f)" % (M, np.median([a["inR"] for a in y]), max(a["inR"] for a in y), np.median([a["left"] for a in y]), max(a["left"] for a in y)))
        fr, nar = [], None
        for tx, k in (("another seed of the throws", dict(s=2)), ("nodes 8 per cent apart", dict(hc=8., h=8.))):
            if have(c_(f, x, KD, (.4,), h=k.get("hc", 3.), s=k.get("s", 1)) + g_(f, x, (1e11,), h=k.get("h", 5.), s=k.get("s", 1))): b, w2, _, _, _, m, _ = look(f, x, (1e11,), (.4,), grp=False, **k); turn = bool(b) or w2[0] != "FITS"; fr += [tx] * turn; P("    %-28s C at history 0.4 %+.1f | %+.1f; galaxies at 1e11 %s of 12: %s" % (tx, w2[1][0], w2[2][0], m, "TURNS IT" if turn else "stands"))
        OUT[f] = dict(word=wd, but=but, x=XV(x), C100=w[1], C300=w[2], groups=gm, gal=n, fragile=fr); P("  WORD %s, %s: %s" % (f, WHAT, wd + ("".join(", BUT " + b for b in but) if wd.startswith("EVERY") else "") + (", FRAGILE (%s)" % "; ".join(fr) if fr and wd.startswith("EVERY") else "")))
    P("\n" + END); json.dump(OUT, open(HERE + "/gwp7_grade_%s.json" % WHAT, "w"), indent=0); open(HERE + "/gwp7_grade_%s.out" % WHAT, "w").write("\n".join(LG) + "\n")

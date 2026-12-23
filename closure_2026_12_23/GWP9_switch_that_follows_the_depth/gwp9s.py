"""GWP9 second try, the vote (FROZEN_CRITERIA.md section 3, AMENDMENT_A1.md): GWP7's runs and lines, the switch carried by the charge and paid for.
  python3 -W ignore -B gwp9s.py main|rows OWN|NEAR N [canonical alt] [gal|cl]      python3 -W ignore -B gwp9s.py grade OWN|NEAR -> gwp9s_grade_OWN.out / .json
Runs lie in _external_data/gwp9. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, time; from concurrent.futures import ProcessPoolExecutor, as_completed
sys_argv = __import__("sys").argv; from gwp9s_lib import *; import gwp_grid as G; EE, KD, GR, MG = (.4, .25, .6), ("xcop", "clash"), ("group1", "group2"), (1e9, 1e10, 1e11, 3e11); LG = []
def P(s=""): print(s, flush=True); LG.append(s)
WHAT = "NEAR" if "NEAR" in sys.argv else "OWN"; CHO = dict(OWN=dict(canonical=.7071, alt=.7071), NEAR=dict(canonical=.577, alt=.5))[WHAT]; XV = lambda x: 1 / math.sqrt(2) if x == .7071 else x
ROW = dict(main={}, seed=dict(seed=2), nodes=dict(nodes=8.), slow=dict(span=1.), own=dict(ownf=1), quick=dict(span=.01), fine=dict(nodes=2.5)); NAME = dict(slow="the time ten times longer", seed="another seed of the throws", nodes="nodes 8 per cent apart", own="own motion pays first", quick="the time a tenth (no vote)", fine="nodes and steps half as wide")
def path(a): return BIG + ("/cl/" if a[0] == "c" else "/gal/") + "s_" + "_".join(("%g" % x if isinstance(x, float) else str(x)) for x in a[1:]) + ".json"
def job(a):
    p = path(a); t = time.time()
    if not os.path.exists(p): o = cluster(a[3], a[1], a[4], XV(a[2]), **ROW[a[5]]) if a[0] == "c" else galaxy(a[1], a[3], a[4], XV(a[2]), **ROW[a[5]]); o["sec"] = time.time() - t; json.dump(o, open(p + ".tmp", "w")); os.replace(p + ".tmp", p)
    return a, time.time() - t
c_ = lambda f, x, kinds=KD + GR, E=EE, r="main": [("c", f, x, k, e, r) for e in E for k in kinds]
g_ = lambda f, x, MM=(1e11, 1e10, 1e9, 3e11), r="main": [("g", f, x, M, i, r) for M in MM for i in range(12)]
def jobs(md, f):
    x = CHO[f]; g = g_(f, x) if md == "main" else [a for r in (["fine"] if "fine" in sys.argv else [z for z in list(ROW)[1:] if z != "fine"]) for a in g_(f, x, (1e11,), r)]; c = c_(f, x) if md == "main" else [a for r in (["fine"] if "fine" in sys.argv else [z for z in list(ROW)[1:] if z != "fine"]) for a in c_(f, x, KD, (.4,), r)]; return g * ("cl" not in sys.argv) + c * ("gal" not in sys.argv)
ld = lambda *a: json.load(open(path(a))); F_ = lambda v: " ".join("%+5.1f" % x for x in v); agree = lambda w: min(w) <= .1 and max(w) >= -.1; have = lambda J: all(os.path.exists(path(a)) for a in J)
def ctl(f): return G.word(f, lambda k, e: json.load(open(T.BIG + "/runs/%s_%s_t0_j0.35_e%g_nopush.json" % (k, f, e))))
def look(f, x, MM=MG, E=EE, r="main", grp=True):
    gm = [[GG.miss(f, ld("c", f, x, k, e, r)["q"], st) for st, k in ((1, "group1"), (2, "group2"))] for e in E] if grp else []; w = G.word(f, lambda k, e: ld("c", f, x, k, e if e in E else E[0], r)); q = [[ld("g", f, x, M, i, r) for i in range(12)] for M in MM]; n = [sum(a["on"] for a in y) for y in q]
    return ["galaxies of %.0e Msun, %d of 12" % (M, k) for M, k in zip(MM, n) if k < 10 and M < 2e11], w, gm, [agree(v) for v in gm], q, n
def word(low, w): return "NOT FIXED (%s)" % "; ".join(low) if low else "LARGE GALAXIES FIXED" if w == "FITS" else "GALAXIES FIXED, CLUSTERS BREAK" if w == "SHUT" else "CANNOT TELL"
if __name__ == "__main__":
    md, FO = sys.argv[1], [f for f in FT if f in sys.argv[2:]] or list(FT); known = all("ALL PASS" in open(HERE + "/gwp9s_check%s.out" % z).read() for z in (("_first",) if md != "grade" else ("_first", "")))
    if md in ("main", "rows"):
        assert known; J = [a for z in zip(*[jobs(md, f) for f in FO]) for a in z if not os.path.exists(path(a))]; t = time.time(); n = 0
        with ProcessPoolExecutor(int(sys.argv[3])) as ex:
            for z in as_completed([ex.submit(job, a) for a in J]): n += 1; a, s = z.result(); o = ld(*a); print("%3d of %d, %4.0f s | %-46s %4.0f s  %s" % (n, len(J), time.time() - t, " ".join(map(str, a[1:])), s, ("on " if o["on"] else "OFF") + " worst %+.3f at %.0f kpc" % (o["worst"], o["at"]) if a[0] == "g" else ""), flush=True)
        print("done"); sys.exit()
    OUT = {}
    for f in FO:
        x = CHO[f]; c = ctl(f); low, w, gm, ga, q, n = look(f, x); wd = "NOT EVALUABLE" if not known or c[0] != "FITS" else word(low, w[0]); but = ["GROUPS MISS"] * (not (ga[0] and any(ga[1:]))) + ["3e11 MSUN FAILS, %d of 12" % n[3]] * (n[3] < 10)
        P("\n%s, %s: the switch at %.1f km/s today, falling as H0/H(z), carried by each charge and paid for" % (f, WHAT, XV(x) * VS[f]))
        P("  galaxies on the law, of 12, at 1e9 1e10 1e11 3e11: %s; worst miss %s dex, middle miss %s" % (n, " ".join("%+.3f" % max((a["worst"] for a in y), key=abs) for y in q), " ".join("%+.3f" % float(np.median([a["worst"] for a in y])) for y in q)))
        P("  clusters: C at 100 kpc (histories 0.4, 0.25, 0.6) %s, at 300 kpc %s; each way of weighing alone %s: %s   (ordinary halos %s)" % (F_(w[1]), F_(w[2]), F_(w[3][1:3]), w[0], c[0]))
        P("  groups, measured over model, dex, no stars to stars equal to gas: %s; middle of the two bodies %s" % ("; ".join("%+.3f to %+.3f %s" % (min(a), max(a), "agree" if b else "miss") for a, b in zip(gm, ga)), " ".join("%+.3f" % np.mean(a) for a in gm)))
        for M, y in zip(MG, q): P("    %.0e Msun, middle (largest): thrown out of R over the charge inside %.3f (%.3f); of what calming cost, own motion paid %.2f (%.2f); refused for want of energy, over what was paid %.2f (%.2f); calm share inside R today, least %.3f" % (M, np.median([a["left"] for a in y]), max(a["left"] for a in y), *(g([a["own"] / max(a["own"] + a["paid"], 1e-300) for a in y]) for g in (np.median, max)), *(g([a["short"] / max(a["own"] + a["paid"], 1e-300) for a in y]) for g in (np.median, max)), min(a["band"][-1][3] for a in y)))
        fr = []
        for r in ("slow", "seed", "nodes", "own", "quick", "fine"):
            if have(g_(f, x, (1e11,), r) + c_(f, x, KD, (.4,), r)):
                l2, w2, _, _, _, m = look(f, x, (1e11,), (.4,), r, False); v = word(l2, w2[0]); w1 = look(f, x, (1e11,), (.4,), "main", False)[1]; base = word([a for a in low if "1e+11" in a], w1[0]); turn = v.split(" (")[0] != base.split(" (")[0]; fr += [NAME[r]] * (turn and r != "quick"); P("    %-28s C at history 0.4 %+.1f | %+.1f, each way alone %+.1f %+.1f, %s; galaxies at 1e11 %s of 12: %s" % (NAME[r], w2[1][0], w2[2][0], w2[3][1], w2[3][2], w2[0], m, "TURNS IT" if turn else "stands"))
        if fr or have(g_(f, x, (1e11,), "slow")): w1 = look(f, x, (1e11,), (.4,), "main", False)[1]; P("    (rows are held against the main run at history 0.4 alone: C %+.1f | %+.1f, each way alone %+.1f %+.1f, %s)" % (w1[1][0], w1[2][0], w1[3][1], w1[3][2], w1[0]))
        ONE = ""
        if WHAT == "NEAR": mid = np.mean(gm[0]); ONE = ("ONE SETTING CARRIES ALL" + ", WEAK" * (abs(gm[0][0] - gm[0][1]) > .3 or abs(mid) > .1)) if not low and not but and w[0] == "FITS" else "NOT ALL (%s)" % "; ".join(low + but + ["clusters " + w[0]] * (w[0] != "FITS")); P("  one setting for all: %s" % ONE)
        OUT[f] = dict(word=wd, but=but, one=ONE, x=XV(x), C100=w[1], C300=w[2], groups=gm, gal=n, fragile=fr); P("  WORD %s, %s: %s" % (f, WHAT, wd + "".join(", BUT " + b for b in but) * (not wd.startswith("NOT")) + (", FRAGILE (%s)" % "; ".join(fr) if fr else "") + ", one program"))
    P("\n" + END); json.dump(OUT, open(HERE + "/gwp9s_grade_%s.json" % WHAT, "w"), indent=0); open(HERE + "/gwp9s_grade_%s.out" % WHAT, "w").write("\n".join(LG) + "\n")

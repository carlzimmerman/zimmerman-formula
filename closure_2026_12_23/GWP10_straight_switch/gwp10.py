"""GWP10 runs and grade (FROZEN_CRITERIA.md 15d761fa12).
  python3 -W ignore -B gwp10.py control|main|rows N      control: runs without push, for known answer (d); main and rows ask for ALL PASS in gwp10_check.out
  python3 -W ignore -B gwp10.py grade                    -> gwp10_grade.out / .json
Runs lie in _external_data/gwp10. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import time; from concurrent.futures import ProcessPoolExecutor
from gwp10_lib import *; import gwp_grid as G1, gwp8_ladder as D; from gwp7 import ctl, ctlg, agree
EE, KD, GR, LG = (.4, .25, .6), ("xcop", "clash"), ("group1", "group2"), []
def P(s=""): print(s, flush=True); LG.append(s)
BASE = dict(x=OWN, tau=2., seed=1, wide=0)                                  # wide: nodes 8 per cent apart in place of 5 (galaxies) and 3 (clusters, groups)
ROWS = {"loss time 1 Gyr": dict(tau=1.), "loss time 4 Gyr": dict(tau=4.), "switch 10 per cent lower": dict(x=.9 * OWN), "switch 10 per cent higher": dict(x=1.1 * OWN), "another seed, nodes 8 per cent apart": dict(seed=2, wide=1)}
def job(kind, f, a, **k): k = {**BASE, **k}; return (kind, f, a, k["x"], k["tau"], k["seed"], k["wide"])
def path(j): kind, f, a, x, tau, seed, wide = j; return BIG + {"c": "/cl/", "g": "/gal/", "h": "/heavy/", "n": "/heavy/nopush_"}[kind] + "_".join([f] + ["%g" % u if isinstance(u, float) else str(u) for u in a] + ["x%.4f" % x, "t%g" % tau, "s%d" % seed, "w%d" % wide]) + ".json"
def one(j):
    kind, f, a, x, tau, seed, wide = j; p, t = path(j), time.time()
    if not os.path.exists(p):
        k = dict(tau=tau, seed=seed, nodes=8. if wide else 3. if kind == "c" else 5.); o = cluster(a[0], f, a[1], x, **k) if kind == "c" else galaxy(f, a[0], a[1], x, **k) if kind == "g" else heavy(f, *a, x=x, push=kind == "h", **k)
        o["sec"] = time.time() - t; json.dump(o, open(p + ".tmp", "w")); os.replace(p + ".tmp", p)
    return p
bins = lambda f, B, S=(1, 0, 2), kind="h", **k: [job(kind, f, (b, s, h), **k) for s in S for b in B for h in range(4)]
bodies = lambda f, E=EE, **k: [job("c", f, (q, e), **k) for q in GR + KD for e in E]
small = lambda f, MM, **k: [job("g", f, (M, i), **k) for M in MM for i in range(12)]
MAIN = [lambda f: bins(f, (2, 1, 0)), bodies, lambda f: small(f, (1e10, 1e9)), lambda f: small(f, (1e11,)), lambda f: bins(f, (3, 4, 5))]
JOBS = dict(control=lambda: bins("canonical", range(6), kind="n"), main=lambda: [j for q in MAIN for z in zip(*[q(f) for f in FT]) for j in z], rows=lambda: [j for r in ROWS.values() for z in zip(*[bins(f, (2, 1, 0), (1,), **r) + bodies(f, (.4,), **r) for f in FT]) for j in z])
ld = lambda *a, **k: json.load(open(path(job(*a, **k))))
def share(f, b, S=(0, 1, 2), **k):
    """weight carried by the runs of a bin that lie on the law from 2 to 60 kpc; the runs"""
    w = sum(WS[s] for s in S); R = {(s, h): ld("h", f, (b, s, h), **k) for s in S for h in range(4)}; return sum(WS[s] / 4 * R[s, h]["on"] for s, h in R) / w, R
def look(f, S=(0, 1, 2), E=EE, **k):
    """lines (b), (c), (e) of the page; with one supply or one history, that one alone"""
    b = [share(f, i, S, **k) for i in range(3)]; c = G1.word(f, lambda q, e: ld("c", f, (q, e if e in E else E[0]), **k)); g = [[GG.miss(f, ld("c", f, (q, e), **k)["q"], st) for st, q in ((1, "group1"), (2, "group2"))] for e in E]; a = [agree(w) for w in g]
    return b, c, g, a, a[0] and (any(a[1:]) or len(E) == 1)
def up(f, b, push=True, shift=0.):
    """pull over the law's at RW, mean over the runs of a bin with the frozen weights; without push the canonical runs, laid on the other footing's law"""
    f_ = f if push else "canonical"; u = np.array([np.mean([10 ** np.array(ld("h" if push else "n", f_, (b, s, h))["d"]) for h in range(4)], 0) for s in range(3)]); M, l = MB[f_][b], lambda g: Q.A0[g] * Q.law(Q.gb(MB[f_][b], RW) / Q.A0[g])
    return np.array(WS) @ u * l(f_) / l(f)
def needs(f, lad, push=True): return [lad.need(f, b, HB[f][b], RW, up(f, b, push)) for b in range(6)]
F_, F2 = (lambda v: " ".join("%+.1f" % x for x in v)), (lambda v: " ".join("%.2f" % x for x in v))
if __name__ == "__main__":
    md = sys.argv[1]; known = os.path.exists(HERE10 + "/gwp10_check.out") and "ALL PASS" in open(HERE10 + "/gwp10_check.out").read()
    if md in JOBS:
        assert md == "control" or known; J = [j for j in JOBS[md]() if not os.path.exists(path(j))]; t = time.time()
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            for i, p in enumerate(ex.map(one, J)):
                if (i + 1) % 12 == 0: print(md, i + 1, "of", len(J), "%.0f s" % (time.time() - t), flush=True)
        print("done", md, len(J), "%.0f s" % (time.time() - t)); sys.exit()
    OUT = {}; lad = {r: D.Ladder(r) for r in "MS"}; outer = "KA3 holds" in open(HERE10 + "/gwp10_check.out").read()
    for f in FT:
        c0, g0 = ctl(f), ctlg(f); b, c, g, a, ga = look(f); sm = {M: [ld("g", f, (M, i)) for i in range(12)] for M in (1e9, 1e10, 1e11)}; n = {M: sum(o["on"] for o in v) for M, v in sm.items()}
        P("\n%s: straight switch, s_c %.1f km/s today, falling as H0/H(z); whole action and exchange on" % (f, OWN * VS[f]))
        P("  (a) small galaxies on the law from 2 kpc to R, of 12: 1e9 Msun %d, 1e10 Msun %d; worst miss %+.3f and %+.3f dex" % (n[1e9], n[1e10], *[max((o["worst"] for o in sm[M]), key=abs) for M in (1e9, 1e10)]))
        for i in range(3):
            w, R = b[i]; P("  (b) %.2e Msun, cold over ordinary %s: weight on the law from 2 to 60 kpc %.2f (0.80 asked); runs on it at supply 0.45, 1, 2.24: %s of 4; worst miss there %s; at R (%.0f kpc) middle %s dex" % (MB[f][i], " ".join("%.0f" % R[s, 0]["X"] for s in range(3)), w, " ".join("%d" % sum(R[s, h]["on"] for h in range(4)) for s in range(3)), " ".join("%+.2f" % max((R[s, h]["worst"] for h in range(4)), key=abs) for s in range(3)), R[1, 0]["R"], " ".join("%+.2f" % np.median([R[s, h]["dR"][-1] for h in range(4)]) for s in range(3))))
        P("  (c) clusters: C at 100 kpc (histories 0.4, 0.25, 0.6) %s, at 300 kpc %s; each way of weighing alone %s: %s   (control %s)" % (F_(c[1]), F_(c[2]), F_(c[3][1:3]), c[0], c0[0]))
        P("  (e) groups, measured over model, dex, no stars to stars equal to gas: %s; middle %s   (ordinary halos: %s)" % ("; ".join("%+.3f to %+.3f %s" % (min(q), max(q), "agree" if y else "miss") for q, y in zip(g, a)), " ".join("%+.3f" % np.mean(q) for q in g), " ".join("agree" if y else "miss" for y in g0)))
        old = "holds" if n[1e11] >= 10 else "SOMETHING BREAKS"; P("  (f) GWP7's old line: 1e11 Msun with 20 and 60 times, 2 kpc to R, on the law %d of 12: %s" % (n[1e11], old)); ok_, o = [], {}
        for r in "MS":
            for nm, N in (("model", needs(f, lad[r])), ("no push", needs(f, lad[r], False))): x2, l, p, z = lad[r].chi(f, N); o[r, nm] = dict(N=N, chi=x2, p=p, law=l)
            q, h = o[r, "model"], o[r, "no push"]; ok_.append(q["p"] > .01); P("  (d) ladder, row %s: star masses needed under the law, measured %s; model %s, chi-square %.1f, p %.4f; no push %s, %.1f; law alone %.1f" % (r, F2(np.exp(lad[r].d["lN_" + f][0])), F2(q["N"]), q["chi"], q["p"], F2(h["N"]), h["chi"], q["law"]))
        bad = ["small galaxies, %.0e Msun, %d of 12" % (M, n[M]) for M in (1e9, 1e10) if n[M] < 10] + ["large galaxies, %.1e Msun, weight %.2f" % (MB[f][i], b[i][0]) for i in range(3) if b[i][0] < .8 - 1e-9] + ["clusters SHUT"] * (c[0] == "SHUT")
        first = lambda bad, c, ga: "SOMETHING BREAKS" if bad else "CANNOT TELL" if c[0] != "FITS" else "ONE RULE CARRIES EVERY SIZE" if ga else "IT CARRIES GALAXIES AND CLUSTERS, BUT GROUPS MISS"
        ctlok = c0[0] == "FITS" and g0[0] and any(g0[1:]); w = first(bad, c, ga) if known and ctlok else "NOT EVALUABLE"; fr = []
        for tx, k in ROWS.items():
            if not all(os.path.exists(path(j)) for j in bins(f, (2, 1, 0), (1,), **k) + bodies(f, (.4,), **k)): P("    row %-38s not run" % tx); continue
            b2, c2, g2, a2, ga2 = look(f, (1,), (.4,), **k); bd = ["%.1e Msun" % MB[f][i] for i in range(3) if b2[i][0] < .8 - 1e-9] + ["clusters SHUT"] * (c2[0] == "SHUT"); w2 = first(bd, c2, ga2); fr += [tx] * (w2 != w)
            P("    row %-38s large galaxies on the law %s of 4, worst %s; C %+.1f | %+.1f; groups %+.2f to %+.2f: %s" % (tx, " ".join("%d" % round(4 * q[0]) for q in b2), " ".join("%+.2f" % max((o_["worst"] for o_ in q[1].values()), key=abs) for q in b2), c2[1][0], c2[2][0], min(g2[0]), max(g2[0]), "stands" if w2 == w else "TURNS IT (%s)" % w2))
        P("  WORD %s: %s%s%s; by GWP7's old line: %s%s" % (f, w, " (%s)" % "; ".join(bad) if bad else "", "" if all(ok_) else ", BUT THE OUTER PULL MISSES" if outer else ", the ladder says nothing", old, ", FRAGILE (%s)" % "; ".join(fr) if fr else ""))
        OUT[f] = dict(word=w, bad=bad, small=n, weight=[q[0] for q in b], C100=c[1], C300=c[2], groups=g, ladder={"%s, %s" % k: v for k, v in o.items()}, outer=all(ok_), old=old, fragile=fr)
    P("\n" + END); json.dump(OUT, open(HERE10 + "/gwp10_grade.json", "w"), indent=0, default=str); open(HERE10 + "/gwp10_grade.out", "w").write("\n".join(LG) + "\n")

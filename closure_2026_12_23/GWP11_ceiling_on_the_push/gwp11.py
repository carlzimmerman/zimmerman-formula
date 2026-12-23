"""GWP11 runs and grade (FROZEN_CRITERIA.md da01753c52).
  python3 -W ignore -B gwp11.py main|ladder|rows N       ask for ALL PASS in gwp11_check.out
  python3 -W ignore -B gwp11.py grade                    -> gwp11_grade.out / .json
Runs lie in _external_data/gwp11. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import time; from concurrent.futures import ProcessPoolExecutor
from gwp11_lib import *; import gwp_grid as G1; from gwp7 import ctl, ctlg, agree
EE, KD, GR, LG = (.4, .25, .6), ("xcop", "clash"), ("group1", "group2"), []
def P(s=""): print(s, flush=True); LG.append(s)
BASE = dict(yc=1.5, tau=2., seed=1, wide=0)                                 # wide: nodes 8 per cent apart in place of 5 (galaxies) and 3 (clusters, groups)
ROWS = {"loss time 1 Gyr": dict(tau=1.), "loss time 4 Gyr": dict(tau=4.), "ceiling 20 per cent lower": dict(yc=1.2), "ceiling 20 per cent higher": dict(yc=1.8), "another seed": dict(seed=2), "nodes 8 per cent apart": dict(wide=1)}
def job(kind, f, a, **k): k = {**BASE, **k}; return (kind, f, a, k["yc"], k["tau"], k["seed"], k["wide"])
def path(j): kind, f, a, yc, tau, seed, wide = j; return BIG + {"c": "/cl/", "g": "/gal/", "h": "/heavy/"}[kind] + "_".join([f] + ["%g" % u if isinstance(u, float) else str(u) for u in a] + ["y%.2f" % yc, "t%g" % tau, "s%d" % seed, "w%d" % wide]) + ".json"
def one(j):
    kind, f, a, yc, tau, seed, wide = j; p, t = path(j), time.time()
    if not os.path.exists(p):
        k = dict(yc=yc, tau=tau, seed=seed, nodes=8. if wide else 3. if kind == "c" else 5.); o = cluster(a[0], f, a[1], **k) if kind == "c" else galaxy(f, a[0], a[1], **k) if kind == "g" else heavy(f, *a, **k)
        o["sec"] = time.time() - t; json.dump(o, open(p + ".tmp", "w")); os.replace(p + ".tmp", p)
    return p
bodies = lambda f, E=EE, **k: [job("c", f, (q, e), **k) for q in GR + KD for e in E]
small = lambda f, MM, **k: [job("g", f, (M, i), **k) for M in MM for i in range(12)]
bins = lambda f, **k: [job("h", f, (b, s, h), **k) for s in (1, 0, 2) for b in (0, 1, 2, 3, 4, 5) for h in range(4)]
MAIN = [lambda f: small(f, (1e11,)), bodies, lambda f: small(f, (1e10, 1e9, 3e11))]
JOBS = dict(main=lambda: [j for q in MAIN for z in zip(*[q(f) for f in FT]) for j in z], ladder=lambda: [j for z in zip(*[bins(f) for f in FT]) for j in z], rows=lambda: [j for r in ROWS.values() for z in zip(*[small(f, (1e11,), **r) + bodies(f, (.4,), **r) for f in FT]) for j in z])
ld = lambda *a, **k: json.load(open(path(job(*a, **k))))
def look_(f, MM, E=EE, **k):
    n = {M: [ld("g", f, (M, i), **k) for i in range(12)] for M in MM}; c = G1.word(f, lambda q, e: ld("c", f, (q, e if e in E else E[0]), **k)); g = [[GG.miss(f, ld("c", f, (q, e), **k)["q"], st) for st, q in ((1, "group1"), (2, "group2"))] for e in E]; a = [agree(w) for w in g]
    return n, c, g, a, a[0] and (any(a[1:]) or len(E) == 1)
def up(f, b, push=True):
    """pull over the law's at RW, mean over the runs of a bin with the frozen weights; without push GWP10's canonical control runs, laid on this footing's law"""
    f_ = f if push else "canonical"; rd = (lambda s, h: ld("h", f, (b, s, h))) if push else (lambda s, h: json.load(open(ROOT + "/_external_data/gwp10/heavy/nopush_canonical_%d_%d_%d_x0.7071_t2_s1_w0.json" % (b, s, h))))
    u = np.array([np.mean([10 ** np.array(rd(s, h)["d"]) for h in range(4)], 0) for s in range(3)]); l = lambda g: Q.A0[g] * Q.law(Q.gb(MB[f_][b], RW) / Q.A0[g]); return np.array(WS) @ u * l(f_) / l(f)
def needs(f, lad, push=True): return [lad.need(f, b, HB[f][b], RW, up(f, b, push)) for b in range(6)]
F_, F2 = (lambda v: " ".join("%+.1f" % x for x in v)), (lambda v: " ".join("%.2f" % x for x in v)); big = lambda v: max((o["worst"] for o in v), key=abs)
first = lambda bad, c, ga: "SOMETHING BREAKS" if bad else "CANNOT TELL" if c[0] != "FITS" else "ONE EQUATION CARRIES EVERY SIZE" if ga else "IT CARRIES GALAXIES AND CLUSTERS, BUT GROUPS MISS"
if __name__ == "__main__":
    md = sys.argv[1]; known = os.path.exists(HERE11 + "/gwp11_check.out") and "ALL PASS" in open(HERE11 + "/gwp11_check.out").read()
    if md in JOBS:
        assert known; J = [j for j in JOBS[md]() if not os.path.exists(path(j))]; t = time.time()
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            for i, p in enumerate(ex.map(one, J)):
                if (i + 1) % 12 == 0: print(md, i + 1, "of", len(J), "%.0f s" % (time.time() - t), flush=True)
        print("done", md, len(J), "%.0f s" % (time.time() - t)); sys.exit()
    OUT = {}; MM = (1e9, 1e10, 1e11, 3e11)
    for f in FT:
        c0, g0 = ctl(f), ctlg(f); n, c, g, a, ga = look_(f, MM); k = {M: sum(o["on"] for o in v) for M, v in n.items()}
        P("\n%s: the push has a ceiling, y_c = 1.5 s_c^2 = %.3g (km/s)^2 today, rising as (H0/H)^2" % (f, 1.5 * (OWN * VS[f]) ** 2))
        P("  galaxies on the law, of 12, at 1e9 1e10 1e11 3e11: %s; worst miss %s; middle miss %s dex" % ([k[M] for M in MM], " ".join("%+.3f" % big(n[M]) for M in MM), " ".join("%+.3f" % np.median([o["worst"] for o in n[M]]) for M in MM)))
        P("  clusters: C at 100 kpc (histories 0.4, 0.25, 0.6) %s, at 300 kpc %s; each way of weighing alone %s: %s   (ordinary halos %s: %s | %s)" % (F_(c[1]), F_(c[2]), F_(c[3][1:3]), c[0], c0[0], F_(c0[1]), F_(c0[2])))
        P("  groups, measured over model, dex, no stars to stars equal to gas: %s; middle %s   (ordinary halos: %s)" % ("; ".join("%+.3f to %+.3f %s" % (min(q), max(q), "agree" if y else "miss") for q, y in zip(g, a)), " ".join("%+.3f" % np.mean(q) for q in g), " ".join("agree" if y else "miss" for y in g0)))
        for M in MM:
            B = [np.array(o["band"]) for o in n[M]]; at = lambda t, i: np.median([b[np.abs(b[:, 0] - t).argmin(), i] for b in B]); P("    %.0e Msun, middle of twelve: potential at the middle over the ceiling at 3, 5, 8, 13.8 Gyr %s; radius of the free part %s kpc; calm share inside R %s; thrown ones inside R %.2f" % (M, F2([at(t, 1) for t in (3, 5, 8, 13.8)]), " ".join("%.0f" % at(t, 2) for t in (3, 5, 8, 13.8)), F2([at(t, 3) for t in (3, 5, 8, 13.8)]), np.median([o["inR"] for o in n[M]])))
        P("    today, history 0.4: radius of the free part, kpc: " + ", ".join("%s %.0f" % (q, ld("c", f, (q, .4))["rfree"]) for q in GR + KD) + "; calm share of the charge inside 300 kpc: " + ", ".join("%.2f" % ld("c", f, (q, .4))["calm300"] for q in GR + KD))
        bad = ["%.0e Msun, %d of 12" % (M, k[M]) for M in MM[:3] if k[M] < 10] + ["clusters SHUT"] * (c[0] == "SHUT"); ctlok = c0[0] == "FITS" and g0[0] and any(g0[1:]); w = first(bad, c, ga) if known and ctlok else "NOT EVALUABLE"; fr = []; nr = []
        for tx, q in ROWS.items():
            if not all(os.path.exists(path(j)) for j in small(f, (1e11,), **q) + bodies(f, (.4,), **q)): P("    row %-27s not run" % tx); nr.append(tx); continue
            n2, c2, g2, a2, ga2 = look_(f, (1e11,), (.4,), **q); k2 = sum(o["on"] for o in n2[1e11]); bd = ["1e11"] * (k2 < 10) + ["clusters"] * (c2[0] == "SHUT"); w2 = first(bd, c2, ga2)
            if bad and not bd and "1e+11" not in " ".join(bad): w2 = w                # a word that rests on another mass is not judged by these rows
            fr += [tx] * (w2 != w); P("    row %-27s 1e11 Msun %2d of 12, worst %+.3f; C %+.1f | %+.1f; groups %+.2f to %+.2f: %s" % (tx, k2, big(n2[1e11]), c2[1][0], c2[2][0], min(g2[0]), max(g2[0]), "stands" if w2 == w else "TURNS IT (%s)" % w2))
        lad_ = {}
        if all(os.path.exists(path(j)) for j in bins(f)):
            import gwp8_ladder as D; outer = "KA3 holds" in open(HERE11 + "/gwp11_check.out").read(); ok_ = []
            for i in range(6): R = {(s, h): ld("h", f, (i, s, h)) for s in range(3) for h in range(4)}; P("    ladder, %.2e Msun, cold over ordinary %s: weight on the law from 2 to 60 kpc %.2f; middle over the law at 5, 20, 60 kpc and R (%.0f) %s dex; free part today %s kpc" % (MB[f][i], " ".join("%.0f" % R[s, 0]["X"] for s in range(3)), sum(WS[s] / 4 * R[s, h]["on"] for s, h in R), R[1, 0]["R"], " ".join("%+.2f" % np.median([np.interp(x, np.geomspace(2., 60., 40), R[1, h]["d60"]) for h in range(4)]) for x in (5, 20, 60)) + " %+.2f" % np.median([R[1, h]["dR"][-1] for h in range(4)]), " ".join("%.0f" % np.median([R[s, h]["band"][-1][2] for h in range(4)]) for s in range(3))))
            for r in "MS":
                lad = D.Ladder(r); o = {}
                for nm, N in (("model", needs(f, lad)), ("no push", needs(f, lad, False))): x2, l, p, z = lad.chi(f, N); o[nm] = dict(N=N, chi=x2, p=p, law=l)
                lad_[r] = o; q, h = o["model"], o["no push"]; ok_.append(q["p"] > .01); P("  ladder, row %s: star masses needed under the law, measured %s; model %s, chi-square %.1f, p %.4f; no push %s, %.1f; law alone %.1f" % (r, F2(np.exp(lad.d["lN_" + f][0])), F2(q["N"]), q["chi"], q["p"], F2(h["N"]), h["chi"], q["law"]))
            lad_["word"] = ("FITS" if all(ok_) else "DOES NOT FIT") if outer else "says nothing"; P("  ladder: " + lad_["word"])
        P("  WORD %s: %s%s%s%s" % (f, w, " (%s)" % "; ".join(bad) if bad else "", ", BUT 3e11 MSUN FAILS, %d of 12" % k[3e11] if k[3e11] < 10 else "", (", FRAGILE (%s)" % "; ".join(fr) if fr else "") + (", rows not run: %d" % len(nr) if nr else "")))
        OUT[f] = dict(word=w, bad=bad, on={"%.0e" % M: v for M, v in k.items()}, C100=c[1], C300=c[2], groups=g, fragile=fr, notrun=nr, ladder=lad_)
    P("\n" + END); json.dump(OUT, open(HERE11 + "/gwp11_grade.json", "w"), indent=0, default=str); open(HERE11 + "/gwp11_grade.out", "w").write("\n".join(LG) + "\n")

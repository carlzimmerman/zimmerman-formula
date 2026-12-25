"""Part B: foretold gap, then the real pairs, once, with the skies that ask each star's RUWE.   python3 -B partB.py -> partB.out"""
from learn import *
from skiesD import members
from testD import load
for l in WIDE: a, b = np.load(os.path.join(OLD, "post_main_%s.npz" % l))["any"], np.load(os.path.join(TMP, "post_ruwe_%s.npz" % l))["any"]; print(NAME[l], "share of kept pairs that hide a star: RUWE not asked %.3f, asked %.3f" % tuple((1 - (1 - x[0]) * (1 - x[1]))[keep(l)].mean() for x in (a, b)))
O, F = {}, {}
for f in FOOTS:
    A, B = load("main", f, "0"), load("ruwe", f, "0"); G = np.array([RD.combine(A, f, {l: (B[l]["f" + h][i], B[l]["m" + h][i]) for l in WIDE})["gap"] for h in "NB" for i in range(NS)]); e = {l: contrast_e for l, contrast_e in ((l, Kind(l, f).base("strong").std(ddof=1)) for l in WIDE)}; w = join({l: 0 for l in WIDE}, e)[1]
    print(f, "foretold: skies with RUWE asked, read with skies that do not ask it: gap %+.3f +- %.3f; partners minus all strong %+.4f" % (G.mean(), G.std() / len(G) ** .5, sum(w[l] * np.load(os.path.join(TMP, "D_ruwe_%s_%s.npz" % (f, l)))["t"].mean() for l in WIDE)))
for f in FOOTS:
    R, T = {}, {}
    for l in WIDE: v = real(l); K = Kind(l, f); R[l] = (float(RD.fitted(v, get(l)["L"], f, keep(l), seeds=5)[0]), float(RD.matched(v, members(K))[0])); T[l] = float(K.con("strong", np.log(v)[None])[0] - K.base("strong", case="ruwe").mean())
    O[f] = RD.combine(load("ruwe", f, "0"), f, R); F[f] = RD.combine(load("main", f, "0"), f, R); print(f, "T by list, RUWE asked", {l: round(x, 3) for l, x in T.items()})
for nm, o in (("RUWE not asked", F), ("RUWE asked", O)):
    o = [o[f] for f in FOOTS]; print("%-15s fit %.2f +- %.2f / %.2f +- %.2f  matched %.2f +- %.2f / %.2f +- %.2f  gap %+.2f +- %.2f / %+.2f +- %.2f  %s; fit %s, matched %s" % (nm, *[x for r in "fm" for q in o for x in (q[r], q["er" + r])], *[x for q in o for x in (q["gap"], q["gaperr"])], RD.word_gap([q["gap"] for q in o], [q["gaperr"] for q in o]), *[RD.word_share([q[r] for q in o], [q["er" + r] for q in o]) for r in "fm"]))

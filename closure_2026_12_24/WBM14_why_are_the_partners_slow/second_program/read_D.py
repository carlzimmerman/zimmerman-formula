"""Second program of WBM14: the real pairs, read once: D.   python3 -B read_D.py -> read_D.out"""
from learn import *
from skiesD import ROWS, members
from testD import load
V = {l: np.log(real(l))[None] for l in ALL6}
own = lambda l, q: V[l if q != "close" else CL[l]]


def contrast(l, f, q, nb=200, **kw):
    K = Kind(l, f, **kw); S = K.base(q); v = own(l, q); return float(K.con(q, v)[0] - S.mean()), float(max(S.std(ddof=1), boots(K, q, v, nb).std(ddof=1)))


print("D. both readings before and after"); O = {}
for r in ROWS:
    kp, pools, n = ROWS[r]
    for w in "01":
        for f in FOOTS:
            T = Teach(f, kp, pools); P = T.fit({(q, l): own(l, q) for q in ("mid", "close") for l in WIDE}); R = {}
            for l in WIDE: v = np.exp(V[l] - (T.pred(l, P) if w == "1" else 0)); R[l] = (float(RD.fitted(v, get(l)["L"], f, keep(l, kp), seeds=5)[0]), float(RD.matched(v, members(Kind(l, f, kp)))[0]))
            O[r, w, f] = RD.combine(load(r, f, w), f, R)
        o = [O[r, w, f] for f in FOOTS]; print("  %-11s %s fit %+.2f / %+.2f  matched %+.2f / %+.2f  gap %+.2f +- %.2f / %+.2f +- %.2f  %s" % (r, ("before", "after ")[int(w)], o[0]["f"], o[1]["f"], o[0]["m"], o[1]["m"], o[0]["gap"], o[0]["gaperr"], o[1]["gap"], o[1]["gaperr"], RD.word_gap([x["gap"] for x in o], [x["gaperr"] for x in o])), flush=True)
    z = []
    for f in FOOTS: a, b = O[r, "0", f], O[r, "1", f]; z += [b["gap"] - a["gap"], max((b["gs"][h] - a["gs"][h]).std(ddof=1) for h in "NB")]
    print("              change of the gap %+.2f +- %.2f / %+.2f +- %.2f" % tuple(z), flush=True)


def shrink(f, w, q): a, b = load("main", f, "0"), load("main", f, w); return float(np.mean([(a[l][q + "B"].mean() - a[l][q + "N"].mean()) / (b[l][q + "B"].mean() - b[l][q + "N"].mean()) for l in WIDE]))


print("  the law's boost left in the readings after teaching (1 = all): fit %s, matched %s" % tuple([round(1 / shrink(f, "1", q), 2) for f in FOOTS] for q in "fm")); WD = {}
for w in "01":
    for q, nm in (("f", "fit"), ("m", "matched")):
        for sp, tx in enumerate(("registered errors in", "and half the spread of the rows", "registered, boost as shrunken")):
            a = [O["main", w, f][q] for f in FOOTS]; e = [O["main", w, f]["er" + q] for f in FOOTS]
            if sp == 1: e = [float(np.hypot(x, np.ptp([O[r, w, f][q] for r in ROWS]) / 2)) for x, f in zip(e, FOOTS)]
            if sp == 2: e = [float(np.hypot(O["main", w, f]["st" + q], O["main", w, f]["sys"] * shrink(f, w, q))) for f in FOOTS]
            WD[w, q, sp] = RD.word_share(a, e); print("  %s %-8s %-32s %.2f +- %.2f / %.2f +- %.2f   from Newton %.1f / %.1f, from the law %.1f / %.1f   %s" % (("before", "after ")[int(w)], nm, tx, a[0], e[0], a[1], e[1], a[0] / e[0], a[1] / e[1], (1 - a[0]) / e[0], (1 - a[1]) / e[1], WD[w, q, sp]))
g = RD.word_gap([O["main", "1", f]["gap"] for f in FOOTS], [O["main", "1", f]["gaperr"] for f in FOOTS]); print("  the lane's word:", WD["1", "f", 0] if g == "IT IS NOT THERE" and WD["1", "f", 0] == WD["1", "m", 0] else "CANNOT TELL")
for f in FOOTS:
    for w in "01": print("  list by list (fit, matched, error of the gap)", f, ("before", "after")[int(w)], {l: tuple(round(float(x), 2) for x in v) for l, v in O["main", w, f]["each"].items()})

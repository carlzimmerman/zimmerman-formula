"""Second program, before the real pairs: what chance has each word of the rules, given my errors?   python3 -B words.py -> words.out"""
from readings import *
from power import T
g = np.random.default_rng(3); n = 20000
print("gap: chance of the words IT IS THERE / CANNOT TELL / IT IS NOT THERE")
for nm, k, ls in (("B, never-used, all pairs", "all", ("N",)), ("C, all three, double-looking left out", "main", WIDE)):
    c = {f: combine(T("main", k, f, ls), f) for f in FOOTS}; a, b = (c[f]["gs"]["N"] for f in FOOTS); r = np.corrcoef(a, b)[0, 1]; e = [c[f]["gaperr"] for f in FOOTS]; z = g.multivariate_normal([0, 0], [[1, r], [r, 1]], n) * e
    for t, s in (("no gap", (0, 0)), ("a third of the old gap", (.16, .14)), ("the old gap, 0.48 / 0.41", (.48, .41))): w = [word_gap(s + x, e) for x in z]; print("   %-38s errors %.2f / %.2f (the footings go together, %.2f)  true: %-26s" % (nm, *e, r, t), "  ".join("%.2f" % np.mean([q == v for q in w]) for v in ("IT IS THERE", "CANNOT TELL", "IT IS NOT THERE")))
print("share: chance of FAVOURS / LEANS / CANNOT TELL (errors with half the spread of the rows taken as 0.05)")
c = {f: combine(T("main", "main", f), f) for f in FOOTS}
for r in "fm":
    e = [float(np.hypot(c[f]["er" + r], .05)) for f in FOOTS]
    for t, s in (("Newton", 0.), ("law", 1.), ("half", .5)):
        z = g.multivariate_normal([0, 0], [[1, .95], [.95, 1]], n) * e; w = [word_share(s + x, e) for x in z[:5000]]; print("   %-8s errors %.2f / %.2f  true: %-7s" % (dict(f="fit", m="matched")[r], *e, t), "  ".join("%s %.2f" % (v, np.mean([q == v for q in w])) for v in sorted(set(w))))

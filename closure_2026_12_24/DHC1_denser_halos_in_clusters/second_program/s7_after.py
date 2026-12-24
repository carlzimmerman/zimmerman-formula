"""Step 7, AFTER the reading and with no vote: how small can the forecast be made, and what would the word need?"""
from forecast import *
from halolib import job, run, FS

g = load()
FC = Forecast()
lone, ins = np.where(g["lone"])[0], np.where(g["in"])[0]
m = Measure(g, lone, ins)
y = m.expected()
sig = g["S"]["sig"][m.cl]
print("the word RULED OUT needs a kind forecast above 3 errors: %.3f dex" % (0.0001 + 3 * np.hypot(0.0117, SYS)))
X = (0.15, 0.25, 0.4, 0.7)
js = []
for x in X:
    js += [job("once_kind_%g" % x, x, 0.064, 0, main=False, broken=True, T=(3.2,)),
           job("once_main_%g" % x, x, 0.064, 0, broken=True, T=(3.2,)),
           job("nodrag_kind_%g" % x, x, 0.064, 0.6, main=False, drag=False, T=(3.2,)),
           job("asked_kind_%g" % x, x, 0.064, 0.6, main=False, T=(3.2,))]
o = run(js)
for f in A0:
    x, u, M = split(y, m.R, f)
    print(f, "forecast kind by quarter of x:", " ".join("%.3f" % q.mean() for q in np.array_split(FC.of("kind", f, y, m.R, sig)[np.argsort(x), 0], 4)))
    for nme, txt in (("asked_kind", "kind, as the page asks, u 0.064"), ("nodrag_kind", "kind, without the drag"),
                     ("once_kind", "kind, all charge broken at one moment"), ("once_main", "main, all charge broken at one moment")):
        F = np.array([FS(o["%s_%g" % (nme, q)][0])[0] for q in X])
        r = REAL["kind" if "kind" in nme else "main"]
        print("  %-40s whole effect at x %s: %s; mean over the galaxies x %.2f: %.3f" % (txt, X, F.round(3), r, r * np.interp(np.log(x), np.log(X), F).mean()))
    for gm in (0.1, 0.2, 0.3, 0.4):
        t = FC.table("kind", 4, x, u, np.full(len(x), np.log(gm)))[:, 0].mean() * REAL["kind"]
        print("  kind with %.1f breakings per Gyr: %.3f" % (gm, t))
from s2_rates import Rates
R = Rates()
z = R.zone()
for s in (500, 750, 1000):
    q = R.gam(s)[z]
    print("sigma %d: share of the members in the zone with fewer than 0.1, 0.2, 0.3, 0.4 breakings per Gyr: %s" % (s, [round(float((q < k).mean()), 3) for k in (.1, .2, .3, .4)]))

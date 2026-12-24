"""GWP14, the controls and the heavy galaxies, no vote, as far as they are finished. python3 -W ignore -B gwp14_beside.py -> gwp14_beside.out. `gwp14.py grade` prints these lines only when all of them are in.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, numpy as np, gwp14 as g
L = []
def P(s): print(s); L.append(s)
for f in ("canonical", "alt"):
    for r, t in (("nobreak", "nothing ever breaks"), ("nochain", "free charge breaks nothing"), ("kick", "the push's energy comes out as a kick"), ("ordinary", "ordinary halos")):
        w = g.G.word(f, lambda k, e: g.ld("c", f, k, e, r)); P("[%s] %-38s clusters %-11s C at 100 kpc, histories 0.4 0.25 0.6: %s | at 300 kpc: %s" % (f, t, w[0], g.F_([g.G.score(f, g.ld("c", f, "xcop", e, r), g.ld("c", f, "clash", e, r), 100.)[0] for e in g.OLD3]), g.F_([g.G.score(f, g.ld("c", f, "xcop", e, r), g.ld("c", f, "clash", e, r), 300.)[0] for e in g.OLD3])))
    P("[%s] nothing ever meets, 3e11 Msun: %s" % (f, "; ".join("history %d %s, worst miss %+.2f dex" % (i, "on" if a["on"] else "off", a["worst"]) for i in (0, 3, 6) for a in [g.ld("g", f, 3e11, i, "nomeet")])))
    for M in (6e11, 1e12):
        q = {i: g.ld("g", f, M, i, "main") for i in range(12) if os.path.exists(g.path(("g", f, M, i, "main")))}; P("[%s] %.0e Msun: %d of %d finished runs on the law; worst miss by history %s; share of charge broken free inside R %s" % (f, M, sum(a["on"] for a in q.values()), len(q), " ".join("%d: %+.2f" % (i, a["worst"]) for i, a in q.items()), " ".join("%.2f" % a["free"][-1] for a in q.values())))
P("GWP14, beside, no vote; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "gwp14_beside.out"), "w").write("\n".join(L) + "\n")

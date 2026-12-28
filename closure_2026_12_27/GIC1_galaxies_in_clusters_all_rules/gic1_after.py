"""GIC1, looks after the word (DEPARTURES.md D6), no vote.   python3 -W ignore -B gic1_after.py sea | lone | read"""
import sys, json, math, os; A = sys.argv[1]; import gic1 as g, numpy as np
OR = ("round500", "o1500_300", "o1000_150")
if A == "sea": [g.one("canonical", gn, o, 80000, "_nosea", sea=False) for gn in ("1e11", "3e10") for o in OR]
if A == "lone":
    b = g.C.build; g.C.build = lambda *a, **k: b(*a, seed=2); g.one("canonical", "1e11", "alone", 160000, "_draw2")
if A == "read":
    L = ["GIC1, looks after the word, no vote. Canonical, 80,000 charges, all mass inside the half-light radius, in the cluster less alone, dex; line -0.065 to +0.075", ""]; al = ("stars", "calm", "free"); j30, j100 = (1 + int(np.abs(g.EDGES - q).argmin()) for q in (30., 100.)); D = {}
    for gn in g.GAL:
        a = g.one("canonical", gn, "alone")
        for o in OR:
            z, w = g.one("canonical", gn, o, 80000, "_nosea"), g.one("canonical", gn, o); r = lambda k, j=0: g.last(z, k, j) - g.last(a, k, j); D[gn, o] = r(al); l, m = g.like(z), g.like(a); L.append("  %s %-9s cluster's charge passes through: %+.4f (vote's run %+.4f) | stars %+.3f, charge %+.3f | like for like %+.3f | near 30 and 100 kpc %+.3f %+.3f | broken %.3f, at rest %.2f" % (gn, o, D[gn, o], g.last(w) - g.last(a), r(("stars",)), r(("calm", "free")), l[0] - m[0], r(al, j30), r(al, j100), 1 - z["out"][-1]["left"], z["out"][-1]["rest"]))
    L.append("  the six inside the line: %d; with the page's words it would read %s" % (sum(map(g.ins, D.values())), "HOLDS" if all(map(g.ins, D.values())) else "STRAINED" if all(g.ins(d) for k, d in D.items() if k[1] != "o1000_150") else "DOES NOT")); L.append("")
    for N, t in ((40000, ""), (80000, ""), (160000, ""), (160000, "_draw2")): z = g.one("canonical", "1e11", "alone", N, t); L.append("  alone, 1e11, %6d charges%s: stars' middle from the start %s kpc after 1 to 5 billion years; at rest %.2f; inner mass moved by %.4f dex at most" % (N, ", other draw" if t else "", " ".join("%.1f" % q["at"] for q in z["out"][10::10]), z["out"][-1]["rest"], max(abs(math.log10(sum(q[w][0] for w in al) / sum(z["out"][0][w][0] for w in al))) for q in z["out"])))
    L.append(g.END); open(g.HERE + "/gic1_after.out", "w").write("\n".join(L) + "\n"); print("\n".join(L))

#!/usr/bin/env python3
"""THQ1, after both programs had reported, by the reader of both: is the law charged for line widths that scatter more than their listed errors?
The blind reader found that FASHI and ALFALFA widths of the same galaxies differ by 0.026 to 0.040 dex, where 0.003 to 0.006 is listed. Here every model gets the same kind of
extra error, x dex in the width of each disc, and may choose x. Spread stays charged from both sides, all else as frozen (32 draws, five star-mass errors). Changes no word.
  python3 -B thq1_width.py part MODEL X      MODEL: law|canonical, law|alt, simba, um; a third word "nolean" leaves the lean of the width rule out      python3 -B thq1_width.py table
Information only. Adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json; sys.dont_write_bytecode = True
import thq1 as H, numpy as np
MS, XS, D = ("law|canonical", "law|alt", "simba", "um"), (0.0, 0.03, 0.045, 0.06, 0.075), os.path.join(H.HERE, "cache"); name = lambda m, x, n="": os.path.join(D, f"width_{m.replace('|', '_')}_{x}{n}.json")
if sys.argv[1] == "part":
    m, x = sys.argv[2], float(sys.argv[3]); n = "nolean" if "nolean" in sys.argv else ""; H.skies(); t = H.discs(**(dict(lean=0.0) if n else {})); t["sw"] = np.hypot(t["sw"], x); st = H.Steps(t); p = m.split("|")
    b = H.Model(t, st, p[0], H.P.A0[p[1]] if len(p) > 1 else None, dict(H.STD), None, nd=32, es=np.array([.04, .08, .12, .16, .20])); T, V = H.seen(b, t["v"]); q = b.fit(T, V); two = b.fit(T, V, (0, 2)); r = np.asarray(q["r"])
    json.dump(dict(C=float(q["C"]), e=float(q["e"]), pen=float(q["pen"]), z={k: float(v) for k, v in zip(b.keys, q["z"])}, no_spread=float(two["C"]), spread_miss=[float(v) for v in r[:, 1]]), open(name(m, x, n), "w")); print(m, x, n, round(float(q["C"]), 1), flush=True)
else:
    J = {(m, x): json.load(open(name(m, x))) for m in MS for x in XS if os.path.exists(name(m, x))}; L = ["THQ1: extra error of each line width, x dex, the same kind for every model; spread charged from both sides. After the fact, changes no word."]
    for m in MS:
        g = [x for x in XS if (m, x) in J]; k = min(g, key=lambda x: J[m, x]["C"]) if g else None
        if g: L.append(f"  {m:14s} C at x " + ", ".join(f"{x}: {J[m, x]['C']:.1f} (star-mass error {J[m, x]['e']:.2f})" for x in g) + f" | best x {k} | hydrogen scale {J[m, k]['z'].get('g', 0):+.1f}, star scale {J[m, k]['z'].get('s', 0):+.1f} errors, penalties {J[m, k]['pen']:.1f} | seen less forecast spread at best {' '.join('%+.4f' % v for v in J[m, k]['spread_miss'])}")
    for ft in ("canonical", "alt"):
        l = "law|" + ft
        for s in ("simba", "um"):
            if (l, 0.0) in J and (s, 0.0) in J: L.append(f"  [{ft}] G({s}): the same x for both " + ", ".join(f"{x}: {J[s, x]['C'] - J[l, x]['C']:+.1f}" for x in XS if (s, x) in J and (l, x) in J) + f" | each its own best x: {min(J[s, x]['C'] for x in XS if (s, x) in J) - min(J[l, x]['C'] for x in XS if (l, x) in J):+.1f}")
    N = {(m, x): json.load(open(name(m, x, "nolean")))["C"] for m in MS for x in XS if os.path.exists(name(m, x, "nolean"))}
    for ft in ("canonical", "alt"):
        g = [x for x in XS if ("law|" + ft, x) in N and ("simba", x) in N]
        if g: L.append(f"  [{ft}] lean of the width rule left out as well: law C " + ", ".join(f"{x}: {N['law|' + ft, x]:.1f}" for x in g) + "; Simba C " + ", ".join(f"{x}: {N['simba', x]:.1f}" for x in g) + "; G(simba) " + ", ".join(f"{x}: {N['simba', x] - N['law|' + ft, x]:+.1f}" for x in g) + f" | each its own best x: {min(N['simba', x] for x in g) - min(N['law|' + ft, x] for x in g):+.1f}")
    open(os.path.join(H.HERE, "thq1_width.out"), "w").write("\n".join(L) + "\nAdopts nothing. kappa = 1/2, 5.41 and L* FITTED; not theory closed.\n"); print("\n".join(L))

#!/usr/bin/env python3
"""WBM13, before the rules, no real speed: what the readings can tell, from the values of wbm13_known.py.   python3 -B wbm13_power.py"""
from wbm13_lib import *
G = (("old", ZO), ("new", ZN), ("all", ZA)); V = lambda f, c, k: dict(np.load(os.path.join(O13, "val_%s_%s_%s.npz" % (f, c, k)))); have = lambda f, c, k: os.path.exists(os.path.join(O13, "val_%s_%s_%s.npz" % (f, c, k)))
get = lambda v, h, st, zs: {z: v["%s|%s|%s" % (z, h, st)] for z in zs}
print("1. errors, skies `main` read by themselves: error of the share (statistics) by the fit and matched, distance between the laws in errors, gap error")
for f in FOOTS:
    for cu in ("all", "p20", "p50", "red05", "p20faint", "p20ruwe"):
        if not have(f, "main", cu): continue
        v = V(f, "main", cu)
        for nm, zs in G:
            S = {k: share(f, {z: v["%s|N|%s" % (z, k)].mean() for z in zs}, get(v, "N", k, zs), get(v, "B", k, zs), k, zs) for k in STEPS}; print("  %-9s %-8s %-3s weak %5d strong %5d | fit %.3f (%.3f) apart %.1f | matched %.3f (%.3f) apart %.1f | gap error %.3f" % (f, cu, nm, sum(v[z + "|n"][0] for z in zs), sum(v[z + "|n"][1] for z in zs), S["fit"]["err"], S["fit"]["stat"], -S["fit"]["zB"], S["matched"]["err"], S["matched"]["stat"], -S["matched"]["zB"], gap(S)[1]))
print("2. a sky of one kind read as if real with skies of another kind: fit, all strong, ten nearest, matched, gap (mean of 96)")
for f in FOOTS:
    for cu in ("all", "p20", "red05"):
        for a, b in (("main", "blind"), ("main", "bare"), ("blind", "main"), ("more", "main"), ("fewer", "main"), ("seed2", "main")):
            if not (have(f, a, cu) and have(f, b, cu)): continue
            va, vb = V(f, a, cu), V(f, b, cu)
            for nm, zs in G:
                o = []
                for h in "NB":
                    S = {k: share(f, {z: va["%s|%s|%s" % (z, h, k)].mean() for z in zs}, get(vb, "N", k, zs), get(vb, "B", k, zs), k, zs)["A"] for k in STEPS}; o.append(" ".join("%+.2f" % S[k] for k in STEPS) + "  gap %+.2f" % (S["matched"] - S["fit"]))
                print("  %-9s %-6s true %-6s read with %-6s %-3s Newton: %s | law: %s" % (f, cu, a, b, nm, *o))

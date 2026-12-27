"""WBM25 checks. C1: second half of a world's skies read with the first half gives back 0 and 1, and no gap. C2: the way back from WBM13's recorded shares gives its gaps. C3: how slow the partners are in each world (ln speed of the 3 most alike strong pairs minus all strong pairs), printed beside WBM13's record. No real speed is loaded.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.argv[1:] = ["none"]
from wbm25_read import *
for w in ("colours", "heavy"):
    for f in ("can", "alt"):
        v = val(w, f, "all"); n = len(v["N"]["N|fit"]) // 2; a = {z: {k: x[:n] for k, x in y.items()} for z, y in v.items()}; T = []
        for h in "NB": S, g = two(f, {z: {s: v[z][h + "|" + s][n:].mean() for s in Q.STEPS} for z in LS}, a, LS); T.append((S["fit"]["A"], S["matched"]["A"], g[0]))
        print("C1 %-8s %-3s fit %.3f, %.3f | matched %.3f, %.3f | gap %+.3f, %+.3f (Newton, the law) %s" % (w, f, T[0][0], T[1][0], T[0][1], T[1][1], T[0][2], T[1][2], "pass" if max(abs(T[0][0]), abs(T[0][1]), abs(T[1][0] - 1), abs(T[1][1] - 1)) < .1 and max(abs(T[0][2]), abs(T[1][2])) < .05 else "FAIL"))
for f in ("can", "alt"):
    d = []
    for cu in CUTS:
        r, v = recorded(f, cu), val("WBM13", f, cu); J = json.load(open(H13_ / ("wbm13_weak_%s_main_%s.json" % (FT[f], cu)))); d += [abs(two(f, r, v, zs)[1][0] - J[k]["gap"][0]) for (g, zs), k in zip(GR, ("old", "new", "all"))]
    print("C2 %s: largest miss %.4f %s" % (f, max(d), "pass" if max(d) < .01 else "FAIL"))
r = {f: recorded(f, "all") for f in ("can", "alt")}
for f in ("can", "alt"):
    print("C3 %s, ln speed: (matched) - (all strong), near / far / never used: real, from the record" % f, " ".join("%+.4f" % (r[f][z]["matched"] - r[f][z]["all strong"]) for z in LS))
    for w in ("WBM13", "none", "flat", "signs", "colours", "heavy"):
        try: v = val(w, f, "all")
        except FileNotFoundError: continue
        print("      world %-8s Newton" % w, " ".join("%+.4f" % (v[z]["N|matched"] - v[z]["N|all strong"]).mean() for z in LS), "| the law", " ".join("%+.4f" % (v[z]["B|matched"] - v[z]["B|all strong"]).mean() for z in LS), "| scatter of one sky", " ".join("%.4f" % (v[z]["N|matched"] - v[z]["N|all strong"]).std(ddof=1) for z in LS))

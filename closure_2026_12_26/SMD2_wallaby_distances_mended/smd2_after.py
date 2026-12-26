"""SMD2, after the fact, no word: who is slow now? Misses at the last ring before and after the mending, by quarter of gas share at like mass, and the slowest gas-rich discs.
nice python3 -W ignore -B smd2_after.py      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import sys; sys.dont_write_bytecode = True
import smd2 as Z; S, np, L10 = Z.S, Z.np, Z.L10
D, B = Z.fresh(), S.before()
for f in S.FOOT:
    for t, way in (("as SMD1 had them", "table"), ("mended", "used")):
        E = Z.sample("Q2", D, B, way); y = L10(E["V"]) - S.base(E, f); r = E["x"] - np.polyval(np.polyfit(E["log_m"], E["x"], 1), E["log_m"]); q = np.digitize(r, np.percentile(r, (25, 50, 75))); print("%-9s %-17s middle miss by quarter of gas share at like mass, poor to rich: %s" % (f, t, " ".join("%+.3f (%d)" % (np.median(y[q == k]), (q == k).sum()) for k in range(4))), "; in the richest quarter below the law: %d" % (y[q == 3] < 0).sum())
O = Z.fresh(); M = Z.mend(O, others=True); a, b = (L10(X["V"]) - S.base(X, "canonical") for X in (O, M)); k = np.where((O["x"] > .477) & S.pick(O, hi=12.))[0]; k = k[np.argsort(a[k])][:12]
print("slowest with more than three times as much gas as stars, canonical: set name distance, mended | miss, mended")
for i in k: print("  %s %-24s %5.1f %5.1f | %+.3f %+.3f" % (O["set"][i], O["name"][i], O["D"][i], M["D"][i], a[i], b[i]))

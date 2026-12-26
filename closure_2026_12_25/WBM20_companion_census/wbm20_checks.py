"""WBM20: the checks of the hidden-star model at every threshold, none left out. Made-up skies against shares already on record; the sum of the reading is not formed.
1 KEEP from the paths that bend visit by visit (WBM15's second program, made-up skies of the record's population with nothing missing), at every line. 2 the share of too fast pairs foretold with the catalogue's own cuts (sky20), against WBM6's record.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wbm20_pop import *
S = REPO / "_external_data" / "wbm15_second"; D = np.load(S / "stars.npz")["D"]; g = lambda k: [np.load(f)["D"] for f in sorted(S.glob("sky_%s_*.npz" % k))]; c = lambda a, x: np.mean([(s > x).sum() for f in a for s in f])
for pop in ("C", "LO", "HI"):
    a, n = g(pop), g("none"); print("bends, record's population %-2s: KEEP at D over" % pop, "  ".join("%g: %.2f +- %.2f" % (x, ((D > x).sum() - c(n, x)) / (c(a, x) - c(n, x)), np.sqrt((D > x).sum()) / (c(a, x) - c(n, x))) for x in (13.8, 20, 30, 60, 100)))
REC = {"near": ((.0368, .0145, .0053), 7386), "far": ((.0510, .0178, .0028), 13086)}; X = indexed("old"); q = X["s"] > 2; wide = np.asarray(X["wide"]); E = cut(X, wide)
for var, keep in (("main", .05), ("main", .11), ("main", .20), ("main", .30), ("main", .40), ("short", .15), ("long", .20), ("record", .30)):
    V = VAR[var]; old = V["keep"]; V["keep"] = keep; p = Pop(X, "old", var); V["keep"] = old
    for truth in (0, 1):
        R = {k: [] for k in REC}
        for i in range(4):
            v, _ = sky20(E, "can", truth, np.random.default_rng([20, 77, i]), p); x = np.hypot(*v.T) / E["vc"]
            for k, w in (("near", E["grp"] == 0), ("far", E["grp"] == 1)): R[k].append([(x[w] > z).mean() for z in (1.2, 1.5, 1.9)])
        print("fast pairs, orbits %-6s KEEP %.2f, %-7s" % (var, keep, ("Newton", "the law")[truth]), " | ".join("%s %s = seen x %s" % (k, np.round(np.mean(R[k], 0), 4), np.round(np.mean(R[k], 0) / np.array(r), 2)) for k, (r, n) in REC.items()), flush=True)
print("seen (over 1.2, 1.5, 1.9 times circular):", REC)

"""WBM27 step 4: K2 failed (the law's form does not describe the five bins), so by section 4 the counted share is used, corrected for each star's limit: the product-limit way for samples cut from below (Lynden-Bell 1971): walking up in q, at each companion the share left is multiplied by 1 - 1/(number of companions that are this heavy or heavier and whose star would have shown this q). A first version walked the wrong way and failed its test below (planted 0.471 came back as 0.548); its numbers were thrown away. A second version asked for companions down to 0.1 and failed as well (0.540): no star here shows one under 0.17, so the count is made over 0.2 and compared with the laws over 0.2.
Also, afterwards and without a vote: the same with a second mass relation (WBM12's, from Gaia's own double stars) if found; and the shape of the misfit.
argv: read. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.argv[1:] = ["none"]
from wbm27_read import *


LOW = .2                                                                # no star of the sample shows a companion under 0.17 of its mass, so the count speaks of 0.2 to 1 only


def share(q, lo, c=.5):
    """share of companions (0.2 to 1) with q over c, limits taken out: product over companions below c of 1 - 1/R, R = companions with q this large or larger whose star shows a companion this light"""
    lo = np.maximum(lo, LOW); k = q >= lo; q, lo = q[k], lo[k]; F = 1.
    for x, n in zip(*np.unique(q[q < c], return_counts=True)): F *= 1 - n / np.sum((lo <= x) & (q >= x))
    return F


def boot(q, lo, n=300, seed=1): r = np.random.default_rng(seed); return np.std([share(q[i], lo[i]) for i in (r.integers(0, len(q), len(q)) for _ in range(n))])


if __name__ == "__main__":
    D = data(); mid = (D["m1"] >= .4) & (D["m1"] <= 1); up, dn = data(.1), data(-.1); O = {}
    rng = np.random.default_rng(3); k = mid & (D["s"] < 100) & (D["lo"] < .85); lo = D["lo"][k]; T_ = [share(LW.draw(-.4, .03, lo, rng), lo) for _ in range(200)]; print("test: planted S %.3f comes back %.3f +- %.3f" % (LW.above(-.4, .03, .5, LOW), np.mean(T_), np.std(T_))); laws = {n: float(LW.above(g, t, .5, LOW)) for n, g, t in (("old", -.9, .032), ("WBM23", .125, .01), ("WBM23 30 to 100 au", -.40, .03))}; print('smallest limit in the sample %.3f, middle %.3f | foretold, share over 0.5 among 0.2 to 1:' % (lo.min(), np.median(lo)), {k: round(v, 3) for k, v in laws.items()})
    for a, b in ((25, 100), (25, 50), (50, 100), (100, 200), (200, 500), (500, 1000), (100, 500)):
        k = mid & (D["s"] >= a) & (D["s"] < b) & (D["lo"] < .85); v = share(D["q"][k], D["lo"][k]); e = boot(D["q"][k], D["lo"][k]); O["%d-%d" % (a, b)] = (v, e); print("%4d to %4d au: counted S %.3f +- %.3f | companions 10 %% heavier %.3f, lighter %.3f | without white-dwarf colours %.3f | 2 arcsec or more %.3f" % (a, b, v, e, share(up["q"][k], up["lo"][k]), share(dn["q"][k], dn["lo"][k]), share(D["q"][k & ~D["wd"]], D["lo"][k & ~D["wd"]]), share(D["q"][k & (D["th"] > 2)], D["lo"][k & (D["th"] > 2)])))
    k = mid & (D["s"] < 100) & (D["lo"] < .85); lo3 = np.maximum(D["lo"], .3); q3 = lambda c: (D["q"][k] > c).sum(); print("without any correction, of companions over 0.3 of their star: over 0.5 are %d of %d = %.3f; the old law says %.3f, WBM23's one law %.3f" % (q3(.5), q3(.3), q3(.5) / q3(.3), *[LW.above(g, t, .5, .3) for g, t in ((-.9, .032), (.125, .01))]))
    json.dump(O, open(OUT / "counted.json", "w"))

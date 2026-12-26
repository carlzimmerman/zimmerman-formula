"""OWH11, a guess after the vote: which strength alpha would the clusters bear, if a halo that empties owes only its true bill?  python3 -W ignore -B owh11_window.py -> owh11_window.out
True bill of a halo of calm mass N, per unit of mass, in (G a0 N)^(1/2): 2/3 alpha - half the mean depth of its push. The page charges alpha - the whole mean depth, at alpha 3.
Then the mass over the law is taken between stored runs, along straight lines in its logarithm: SZE1's runs at alpha 1.5, 2.4, 3 (nobody arrives in a halo), plus the bill's share of the way from SZE1 to MIDDLE or HARD. Three histories for the clusters (0.4, 0.25, 0.6), two for the groups, as the rows have. Then once more by the vote's whole rule, all seven histories: there the runs in which nobody arrives in a halo are known at alpha 0 (GWP14's, breaking for nothing) and 3 only. No run is made and no word hangs on this. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; alpha by hand; footings never pooled."""
import json
import os
import numpy as np
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "owh11.py")).read()
g = dict(__file__=os.path.abspath(__file__), __name__="window")
exec(compile(src[:src.rindex("if __name__")], "owh11.py", "exec"), g)
fits, EE, grp, word, KD, GR, RE, ld, G_, PA, MASS, WEIGHT, GA = (g[k] for k in ("fits", "EE", "grp", "word", "KD", "GR", "RE", "ld", "G_", "PA", "MASS", "WEIGHT", "GA"))
sz = lambda f, k, e, r: np.log(np.maximum(json.load(open(g["T"].ROOT + "/_external_data/sze1/cl/%s_%s_%g_%s.json" % (f, k, e, r)))["q"], 1e-3))
O = []
say = lambda s: (O.append(s), print(s, flush=True))


def bills(f, z):
    """per unit of mass, over all galaxies: the page's bill at alpha 3, and alpha -> the true one"""
    c, y = [], []
    for M in MASS:
        N, _, u, d = PA.halo(M, PA.A[f], z)
        c.append(np.sqrt(GA[f] * N))
        y.append(np.trapezoid(d, u) if hasattr(np, "trapezoid") else np.trapz(d, u))
    c, y = np.array(c), np.array(y)
    return (WEIGHT * (3 - y) * c).sum(), lambda a: (WEIGHT * np.maximum(2 * a / 3 - y / 2, 0) * c).sum(), (WEIGHT * y).sum()


say("OWH11, a guess between stored runs, no run made. C at 100 kpc in errors at histories 0.4, 0.25, 0.6, minus: too heavy")
for f in g["FO"]:
    say("\n" + f)
    for r, z in (("middle", 1.), ("hard", 0.)):
        full, true, y = bills(f, z)
        for a in (1.5, 1.7, 2., 2.4, 2.7, 3.):
            t = true(a) / full

            def q(k, e):
                A = [sz(f, k, e, n) for n in ("a15", "a24", "main")]
                b = np.array([np.interp(a, (1.5, 2.4, 3.), v) for v in zip(*A)])
                return dict(ld(f, k, e, r), q=list(np.exp(b + t * (np.log(np.maximum(ld(f, k, e, r)["q"], 1e-3)) - A[2]))))
            w, gg = G_.word(f, q), grp(f, q, RE)
            say("  %-6s alpha %.1f: bill %.2f of the page's; clusters %s; groups %s: %s" % (r.upper(), a, t, " ".join("%+.1f" % x for x in w[1]), ", ".join("%+.2f to %+.2f" % (min(v), max(v)) for v in gg), word(w[0], gg)))
say("\nBy the vote's whole rule, all seven histories")
for f in g["FO"]:
    _, co, _ = fits(f, lambda k, e: g["Z1"]["old"](f, k, e, "ordinary"), EE)
    say("\n%s, histories %s; ordinary halos %s" % (f, " ".join("%g" % e for e in EE), " ".join("%+.1f" % co[e, 100.][0] for e in EE)))
    for r, z in (("middle", 1.), ("hard", 0.)):
        full, true, y = bills(f, z)
        for a in (1., 1.5, 1.7, 2., 2.4, 3.):
            t = true(a) / full

            def q(k, e):
                b0, b3 = np.log(np.maximum(g["Z1"]["old"](f, k, e, "main")["q"], 1e-3)), sz(f, k, e, "main")
                h = ld(f, k, e, r)
                return dict(h, q=list(np.exp(b0 + a / 3 * (b3 - b0) + t * (np.log(np.maximum(h["q"], 1e-3)) - b3))))
            w, s, _ = fits(f, q, EE, co)
            say("  %-6s alpha %.1f: clusters %s; %s" % (r.upper(), a, " ".join("%+.1f" % s[e, 100.][0] for e in EE), word(w, grp(f, q, EE))))
say("\n" + g["END"])
open(os.path.join(g["MY"], "owh11_window.out"), "w").write("\n".join(O) + "\n")

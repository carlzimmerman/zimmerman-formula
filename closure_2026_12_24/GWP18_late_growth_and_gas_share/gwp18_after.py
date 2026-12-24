"""GWP18, after the fact: all four misses of a point taken together; what is left if gas share follows growth only half as well as the ceiling allows; what late ordinary matter does. python3 -W ignore -B gwp18_after.py -> gwp18_after.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os; sys.dont_write_bytecode = True; sys.argv = ["gwp18.py", "none"]; from gwp18 import *; from scipy.stats import chi2, norm
for ft in FT:
    A, B, C = (json.load(open(rd(x, ft, 0))) for x in "ABC"); g = lambda f: fill([[f("%g %g" % (e, l)) for l in LAM] for e in ETA], 0, 0); a, e, l = g(lambda k: A[k]["all"]["z"]); Z = dict(A=a, B=g(lambda k: B[k]["z"])[0], shape=g(lambda k: C[k]["zs"])[0], height=g(lambda k: C[k]["zh"])[0]); q = sum(z * z for z in Z.values()); L_ = np.broadcast_to(l, q.shape)
    for n, c, k in (("no late growth", 0, 3), ("half the ceiling, 0.23", .235, 3), ("up to the ceiling 0.47", .47, 2), ("no ceiling", 1.5, 2)):
        r = np.where(L_ <= c + 1e-9, q, np.inf); i = np.unravel_index(r.argmin(), r.shape); p = chi2.sf(q[i], k); P("[%s] %-24s smallest sum of squares of the four misses %5.1f at eta %.2f, lam %.2f (%s); %d left over: as rare as %.1f errors" % (ft, n, q[i], e[i[0]], l[i[1]], " ".join("%s %+.1f" % (x, z[i]) for x, z in Z.items()), k, norm.isf(p / 2)))
    sA, sB = g(lambda k: A[k]["all"]["beta"])[0], g(lambda k: B[k]["beta"])[0]; law = json.load(open(os.path.join(D22, "GSH1_gas_share_of_equal_discs", "gsh1.json")))[ft]["models"]["law"]["beta"]; EB = Edges(ft); lb = float(EB.w @ [EB.E[w]["b"][0] for w in EB.SM]); i = int(np.argmin(abs(e - 2)))
    for c in (0., .235, .47): j = int(np.argmin(abs(l - c))); P("[%s] eta 2, lam %.2f: slope left A %+.3f of the law's %+.3f (%.0f per cent taken away), B %+.3f of %+.3f (%.0f per cent)" % (ft, l[j], sA[i, j], law, 100 * (1 - sA[i, j] / law), sB[i, j], lb, 100 * (1 - sB[i, j] / lb)))
    for X in (5.41, 8.):
        for a_ in (.7, 1.4):
            o = []
            for s in ("", "_late"): z = np.load("%s/%s_%g_%g_%g%s.npz" % (B18, ft, 1e10, X, a_, s)); y = z["g"] / 10 ** z["d"] / AK[ft]; x = y * y / (1 + y); o.append(np.interp(np.log((.03, .06, .1, .2)), np.log(x[::-1]), z["d"][::-1]))
            P("[%s] X %g, growth %g, 1e10 Msun: miss of the pull at 0.03, 0.06, 0.1, 0.2 a0 of ordinary pull: ordinary matter at 3 Gyr %s; at 6 Gyr %s" % (ft, X, a_, *(" ".join("%+.3f" % v for v in w) for w in o)))
P("A and B share part of their errors (star masses), so the sum of squares is somewhat too strict."); P(END); open(os.path.join(HERE, "gwp18_after.out"), "w").write("\n".join(LG) + "\n")

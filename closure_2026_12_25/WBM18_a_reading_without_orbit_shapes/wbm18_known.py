"""WBM18: made-up skies with known answers, on the real pairs' places, masses and errors. argv: set (old / solved / new) foot case nsky seed0
case: main; shapes published / round / long; hidden stars none / f10 / f40 / slow (read with the published kind of kick); k1 / k27 (errors); mass (a slope with mass); size (steeper law of orbit sizes, read with the usual one)."""
from wbm18_fit import *
import json, time


def sample(name):
    if name == "old": return join(*[load(k) for k in ("U", "R", "cU", "cR")], grp=(0, 1, 0, 1))
    if name == "solved": return join(load("17"))
    return join(*[load(k) for k in ("N", "cN")], grp=(0, 0))


def kicks(name, D, N, kind, foot, uc=UC):
    """what one hidden star does, for one set, kind of hidden star and footing, kept on disk (made-up skies only); uc = where the sum stops"""
    Z = []
    for tr in (0, 1):
        g = OUT / ("kick_%s_%s_%s%d.npz" % (name, kind, foot, tr))
        if not g.exists(): h, st, t = kick(D, N, foot, tr, slow=kind == "slow"); np.savez(g, h=h, st=st, t=t)
        Z.append(np.load(g))
    j = UCS.index(uc); return (np.array([z["h"][j] for z in Z]), np.array([z["st"][j] for z in Z])), np.array([z["t"] for z in Z])


CASES = {"main": {}, "published": dict(shape="published"), "round": dict(shape="round"), "long": dict(shape="long"), "none": dict(f=0.), "f10": dict(f=.10), "f40": dict(f=.40), "slow": dict(f=.2, slow=True), "publ": dict(slow=False), "k1": dict(k2=1.), "k27": dict(k2=2.71), "mass": dict(scale=1.08, mslope=-.10), "size": dict(size=(1.53, 1.90, 2.14))}
if __name__ == "__main__":
    nm, foot, case, n, s0 = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]); t = time.time(); D = sample(nm); N = counts(); B, NL = boost(D, foot); K = [kicks(nm, D, N, x, foot) for x in ("published", "slow")]; H = K[0][0][0][0]; R = {}
    if case == "main": y0 = D["gN"] / W.A0[foot]; print(nm, foot, "pairs", len(y0), "under a0", int((y0 < 1).sum()), "| mean B under a0 %.3f, over 10 a0 %.3f | mean H %.2f, %.2f | set up %.0f s" % (B[y0 < 1].mean(), B[y0 > 10].mean(), H[y0 < 1].mean(), H[y0 > 10].mean(), time.time() - t))
    for tr in (0, 1):
        Q = []
        for i in range(n): y, u = y_of(D, sky(D, foot, tr, np.random.default_rng([18, 21, s0 + i, tr]), **CASES[case]), N); Q.append([np.r_[fit(D, y, u, B, h, NL, t_)] for h, t_ in K])
        Q = np.array(Q); R[tr] = p = Q.mean(1); R["kinds%d" % tr] = Q[:, :, 0]
        npar = p.shape[1] // 2; ng = (npar - 3) // 2; print("%-6s %-3s %-9s truth %d: beta %.3f +- %.3f (scatter %.3f, stated %.3f) | m %.3f c %.2f +- %.2f | A" % (nm, foot, case, tr, p[:, 0].mean(), p[:, 0].std(ddof=1) / np.sqrt(n), p[:, 0].std(ddof=1), p[:, npar].mean(), p[:, 1].mean(), p[:, 2].mean(), p[:, 2].std(ddof=1)), np.round(p[:, 3:3 + ng].mean(0), 3), "f", np.round(p[:, 3 + ng:npar].mean(0), 3), "+-", np.round(p[:, 3 + ng:npar].std(0, ddof=1), 3), flush=True)
    np.savez(OUT / ("known_%s_%s_%s_%d.npz" % (nm, foot, case, s0)), N=R[0], L=R[1], kN=R["kinds0"], kL=R["kinds1"])

"""WBM19: made-up skies with known answers on the triples' places, masses and errors. argv: foot case nsky seed0 [errmax]"""
from wbm19_lib import *
import json
PRIOR = {1: (0., .10), 3: (1., .05), 4: (.25, .15)}                     # told from outside: slope with mass, mass scale, share with a further hidden star (one group, so p = beta, m, c, A, f)
CASES = {"main": {}, "round": dict(shape="round"), "long": dict(shape="long"), "none": dict(f=0.), "f40": dict(f=.40), "slow": dict(f=.2, slow=True), "k27": dict(k2=2.71), "steep": dict(size=SIZES9["steep"]), "flat": dict(size=SIZES9["flat"]), "scale": dict(scale=1.10)}


def read(D, v, foot, K, k2=1.17, shape="measured", size="main", uc=UC, prior=PRIOR, use=None, B=None):
    N = counts9(); y, u = y_of(D, v, N, k2); b, NL = boost(D, foot, shape, size); return np.array([np.r_[fit(D, y, u, b, H, NL, t, uc=uc, prior=prior, free_c=False, use=use)] for H, t in K])


if __name__ == "__main__":
    foot, case, n, s0 = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); em = float(sys.argv[5]) if len(sys.argv) > 5 else .15; D = sample(em) if em == .15 else None; K = [kicks9(D, x, foot) for x in ("published", "slow")]; R = {}
    if case == "main": y0 = D["gN"] / W.A0[foot]; print(foot, "systems", len(y0), "under a0", int((y0 < 1).sum()), "over 6 a0", int((y0 > 6).sum()))
    for tr in (0, 1):
        Q = np.array([read(D, made(D, foot, tr, np.random.default_rng([19, 21, s0 + i, tr]), **{"f": .25, **CASES[case]}), foot, K) for i in range(n)]); p = Q.mean(1); R["NL"[tr]] = p; print("%-3s %-6s truth %d: beta %.3f +- %.3f (scatter %.3f, stated %.3f) | m %.3f A %.3f f %.3f | slow less published kicks %.3f" % (foot, case, tr, p[:, 0].mean(), p[:, 0].std(ddof=1) / n ** .5, p[:, 0].std(ddof=1), p[:, 5].mean(), p[:, 1].mean(), p[:, 3].mean(), p[:, 4].mean(), (Q[:, 1, 0] - Q[:, 0, 0]).mean()), flush=True)
    np.savez(OUT9 / ("known_%s_%s_%d.npz" % (foot, case, s0)), **R)

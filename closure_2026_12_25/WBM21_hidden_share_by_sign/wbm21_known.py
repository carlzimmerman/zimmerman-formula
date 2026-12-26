"""WBM21 step 2: made-up skies in which pairs with signs carry more hidden stars than pairs without (shares of step 1's strong pairs), read with one share a kind (fit21) and with one share a set (fit20).
argv: FOOT PLANTED NSKY SEED [READ]   PLANTED, READ: a mix of WBM20 (main, heavy, light, ...); `plain` before PLANTED: the same share for all kinds
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wbm21_lib import *


def shares(foot, D, cl, T=None, B=None, NL=None, y=None, u=None):
    """what a pair's kind does to the odds of a hidden star, from the real strong pairs, beta held at 0 and at 1 (mean of the logs): what the skies are given"""
    f = OUT21 / ("shares_%s.npz" % foot)
    if not f.exists(): np.savez(f, phi=np.exp(np.mean([np.log(fit21(D, cl, y, u, B, T, NL, use=D["gN"] / W.A0[foot] > 6, beta=b, full=True)[2]["phi"]) for b in (0., 1.)], 0)))
    return np.load(f)["phi"]


if __name__ == "__main__":
    plain = sys.argv[1] == "plain"; a = sys.argv[1 + plain:]; foot, planted, n, s0 = a[0], a[1], int(a[2]), int(a[3]); read = a[4] if len(a) > 4 else "main"; t0 = time.time()
    N = counts(); Ds, J, T, B, NL = together(SETS, foot, read); cl = kinds(Ds, J); V = {k: R18.motions(k) for k in SETS} if not (OUT21 / ("shares_%s.npz" % foot)).exists() else None
    if V: Tm = T if read == "main" else together(SETS, foot, "main")[2]; y, u = [np.concatenate(x) for x in zip(*[y_of(D, V[k], N, 1.17) for k, D in Ds.items()])]; shares(foot, J, cl, Tm, B, NL, y, u)
    fs = shares(foot, J, cl) * (0 if plain else 1) + plain; pops = {}; i0 = 0
    for k, D in Ds.items(): m = len(D["s"]); pops[k] = Pop(D, k, planted); pops[k].F = share(fs[i0:i0 + m], pops[k].F); i0 += m
    for tr in (0, 1):
        Q, O = [], []
        for i in range(n):
            y, u = (np.concatenate(x) for x in zip(*[y_of(D, sky20(D, foot, tr, np.random.default_rng([21, 31, s0 + i, tr, len(k)]), pops[k])[0], N) for k, D in Ds.items()])); p, e = fit21(J, cl, y, u, B, T, NL); Q.append(np.r_[p[:7], e[:7], p[7:]]); O.append(fit20(J, y, u, B, T, NL)[0][0])
        Q, O = np.array(Q), np.array(O); b = Q[:, 0]; tag = ("plain-" if plain else "") + planted; print("%-3s planted %-12s read %-6s truth %d: beta %.3f +- %.3f (scatter %.3f, stated %.3f) | one share a set: %.3f +- %.3f (scatter %.3f) | m %.3f c %.3f A" % (foot, tag, read, tr, b.mean(), b.std(ddof=1) / n ** .5, b.std(ddof=1), Q[:, 7].mean(), O.mean(), O.std(ddof=1) / n ** .5, O.std(ddof=1), Q[:, 1].mean(), Q[:, 2].mean()), Q[:, 3:7].mean(0).round(3), "| %.0f s" % (time.time() - t0), flush=True); np.savez(OUT21 / ("known_%s_%s_%s_%d_%d.npz" % (foot, tag, read, tr, s0)), Q=Q, O=O)

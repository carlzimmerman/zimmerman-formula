"""FWT1, after the fact, no vote. (a) The one ordinary halo mass that suits the 26 satellites best, for fairness. (b) The threshold the satellites ask for by themselves, beside the 0.0741 that discs and the early universe set.
  python3 -B fwt1_after.py -> fwt1_after.out.   Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
from fwt1_weight import *; import fwt1_weight as W; LOG.clear(); Z = o.satellites(); rng = np.random.default_rng(1)
P("FWT1, after the fact: %d satellites" % len(Z)); P("(a) an ordinary halo of one mass for all, concentration 21")
Ms = 10 ** np.arange(7.6, 9.81, .2); R = [grade(Z, [nfw(z, M) for z in Z]) for M in Ms]
for M, r in zip(Ms, R): P("    %.1e Msun: G %+.3f, %2d off, scatter %.3f" % (M, r[0], r[1], r[3].std()))
k = int(np.argmin([r[1] + abs(r[0]) for r in R])); P("    best: %.1e Msun, %d off, G %+.3f" % (Ms[k], R[k][1], R[k][0]))
P("(b) the threshold alone moved, the rest as it is"); T_ = np.r_[.02, .03, .04, .05, .06, .0741, .09, .105, .12, .14, .17, .2, .25]
for f in A0:
    S = np.array([[model(z, f, t) for z in Z] for t in T_]); g = [grade(Z, s) for s in S]
    for t, x in zip(T_, g): P("    %-9s threshold %.4f (%.1e m/s2): G %+.3f, %2d off" % (f, t, t * dict(canonical=9.3603e-11, alt=1.1312e-10)[f], x[0], x[1]))
    lo = np.log10(np.array([z["sig"] for z in Z])[None] / S); zero = lambda q: float(np.exp(np.interp(0, -np.median(q, 1), np.log(T_)))); b = [zero(lo[:, rng.integers(0, len(Z), len(Z))]) for _ in range(2000)]; a0 = dict(canonical=9.3603e-11, alt=1.1312e-10)[f]; c = zero(lo)
    P("    %-9s G is nil at a threshold of %.3f, 68 per cent %.3f to %.3f (satellites drawn again): a cold pull of %.2e m/s2; share of draws at or under 0.0741: %.3f" % (f, c, *np.percentile(b, [16, 84]), c * a0, np.mean(np.array(b) <= .0741)))
P("FWT1; information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(HERE + "/fwt1_after.out", "w").write("\n".join(LOG) + "\n")

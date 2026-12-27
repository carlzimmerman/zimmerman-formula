"""WBM30: is the joined polynomial of the densities good enough, and are the slopes right? Made-up changes only. -> grid.out
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.argv[1:] = []
from wbm30 import *
K = table(); g = np.random.default_rng(1)
for C, two in ((Side, False), (Stars, False), (Side, True)):
    t = time.time(); T = C("truth", "slow", K, keep=True); A = C("old", "slow", K, two=two); O = T.O; A.set(T.draw(g.random(len(O)) < O / (1 + O), g, N0)); t1 = time.time(); worst = 0
    for _ in range(4): p = N0 + g.normal(size=8) * np.r_[np.full(5, .08), .04, .1, .5]; e = [np.log(v) for v in A.two_(A.lk(p), p[7])]; q = A.both(A.lk(p), p[7])[0]; worst = max(worst, *(float(np.quantile(np.abs(a - b), .999)) for a, b in zip(e, q))); tot = [float((a - b).sum()) for a, b in zip(e, q)]
    f, G = A.slow(p, .7); N = [(A.slow(p + h, .7)[0] - A.slow(p - h, .7)[0]) / .002 for h in .001 * np.eye(8)]; t2 = time.time(); r = fit_slow(A, .7)[1]
    print(C.__name__, "two bell curves" if two else "Student", "| ln density off by at most (99.9 per cent)", round(worst, 4), "| summed over all pairs", np.round(tot, 3).tolist(), "| slopes, largest difference", round(float(np.abs(G - N).max()), 3), "of", round(float(np.abs(G).max())), "| made ready %.0f s, one fit %.2f s" % (t1 - t, time.time() - t2), flush=True)

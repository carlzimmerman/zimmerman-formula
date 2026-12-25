"""WBM17, after the second pass: are the made-up spreads (templates) too noisy? The likelihood along beta for the real pairs, and for four halves of nothing but template noise: each template redrawn within its own counting noise."""
import os; os.environ["WBM17_SHAPES"] = "own"
from wbm17_read import *
D, o = setup("main"); v = np.load(OUT / "locked_motion.npz")["dv"][D["row"]]
for ft in ("can", "alt"):
    F = Fit2("main", ft); x = np.log(np.hypot(*v.T) / D["vc"]); k = cls(D, ft); w = np.ones(len(x)); g = np.random.default_rng(4); n0 = np.bincount(k, minlength=7); reps = np.where(np.arange(7) < 5, 36, 6)
    def prof(F): return np.array([min(minimize(lambda p: F.nll((b, p[0], p[1]), x, k, w), s, method="Nelder-Mead", options=dict(xatol=1e-3, fatol=1e-2)).fun for s in ((0., .2), (.05, .3))) for b in np.arange(-1, 2.01, .25)])
    p = prof(F); print(ft, "beta", np.arange(-1, 2.01, .25), "\n   -ln L above its lowest", (p - p.min()).round(1)); lT = F.lT.copy(); best = []
    for r in range(8):
        n = np.exp(lT) * DX * (n0 * reps)[None, None, :, None]; e = gaussian_filter1d(g.standard_normal(n.shape) * np.sqrt(np.maximum(n, 1) ), 1.2, axis=3); F.cf = np.tensordot(np.linalg.inv(np.vander(BET, 4, increasing=True)), np.log(np.maximum(n + e, .05) / DX / (n0 * reps)[None, None, :, None]), 1); best.append(F(D, v, w)[0])
    print("   beta with the templates redrawn within their noise, 8 times:", np.round(best, 2), "scatter %.2f" % np.std(best, ddof=1))

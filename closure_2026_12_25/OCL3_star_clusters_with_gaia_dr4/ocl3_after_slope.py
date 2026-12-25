"""OCL3, after the reading: how much slope with size survives when the LISTED sizes scatter about the true ones? Real listed masses and sizes; made-up speeds; own scatter 0.15, reading error 0.09. No motion opened.
The true sizes are then less spread than the listed ones: true = middle + k (listed - middle) + noise, k = 1 - (error / listed spread)^2. (A first version scattered the true sizes about the listed ones, which can never flatten a slope; it was thrown away.)"""
from ocl3_lib import *
c, m = load(); s, U = pick(c, m); U = U[~U.seen & (U.NJ <= 250)].reset_index(drop=True); n = len(U); lM, lR, lD = (np.log10(x.values) for x in (U.M, U.R, U.distance_50 / 1000)); print(f"{n} clusters; spread of log size {lR.std():.3f}, log mass {lM.std():.3f}; read: slope with size -0.15 +- 0.06, with mass +0.19 +- 0.02")
X = np.c_[np.ones(n), lM, lR, lD]; g = np.random.default_rng(3); J = ("Newton", "Newton + 0.18 km/s", "between, as read (A 0.31)", "the law", "the law, softly lost to A 0.31")
def true(l, e): k = 1 - (e / l.std()) ** 2; return l.mean() + k * (l - l.mean()) + g.normal(0, 1, n) * e * k ** .5
for es in (0, .05, .1, .12):
    o = {j: [] for j in J}
    for _ in range(60):
        M, R = 10 ** true(lM, .1), 10 ** true(lR, es); N, W = spread(M, R), spread(M, R, A0["canonical"])
        for j, v in zip(J, (N, np.hypot(N, .18), N ** .69 * W ** .31, W, .4 * W)): o[j].append(np.linalg.lstsq(X, np.log10(v) + g.normal(0, .15, n) + g.normal(0, .09, n), rcond=None)[0])
    for j in J: a = np.array(o[j]); print(f"size error {es:4.2f} dex  {j:32s} slope with size {a[:, 2].mean():+.2f} +- {a[:, 2].std():.2f}, with mass {a[:, 1].mean():+.2f} | passes the guard in {np.mean(a[:, 2] <= -.1 - 2 * a[:, 2].std()):.0%}")

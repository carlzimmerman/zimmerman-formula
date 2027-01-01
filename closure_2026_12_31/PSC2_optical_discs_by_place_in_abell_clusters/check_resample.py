"""PSC2, added after the reading (not on the frozen page): errors by resampling whole clusters and single galaxies, the inner-less-outer and lowest-Pi differences against their forecasts, and the brightness slope. Reads galaxies_<footing>.csv. Information only."""
import sys, numpy as np, pandas as pd
import pathlib; D = str(pathlib.Path(__file__).resolve().parent) + '/'
def rob(A, y, k=1.5):            # the Virgo lane's Huber fit, copied
    w = np.ones(len(y))
    for _ in range(60):
        p = np.linalg.solve((A.T * w) @ A, (A.T * w) @ y); r = y - A @ p; s = 1.4826 * np.median(np.abs(r - np.median(r))); w = np.minimum(1, k * s / np.maximum(np.abs(r), 1e-9))
    return p, s
for f in ('canonical', 'alt'):
    g = pd.read_csv(D + f'galaxies_{f}.csv'); A = lambda q: np.c_[np.ones(len(q)), q.MI + 21, q.P2, q.P3]
    p, s = rob(A(g), g.miss.values); print(f'== {f}: {len(g)} galaxies, refit b2 {p[2]:+.3f} b3 {p[3]:+.3f} (read.out: same main fit)')
    cl = g.hot_gas_cluster.values; u = np.unique(cl); rng = np.random.default_rng(5); B = []
    for _ in range(2000):
        pick = rng.choice(u, len(u)); q = pd.concat([g[cl == c] for c in pick]); B.append(rob(A(q), q.miss.values)[0][2:])
    B = np.array(B); print(f'   resampling whole clusters (2000): b2 {np.median(B[:,0]):+.2f} +- {B[:,0].std():.2f}, b3 {np.median(B[:,1]):+.2f} +- {B[:,1].std():.2f}; b2 + 3 errors = {p[2] + 3 * B[:,0].std():.2f}, b3 + 3 errors = {p[3] + 3 * B[:,1].std():.2f}')
    Bg = []
    for _ in range(2000):
        i = rng.integers(0, len(g), len(g)); q = g.iloc[i]; Bg.append(rob(A(q), q.miss.values)[0][2:])
    Bg = np.array(Bg); print(f'   resampling galaxies (2000): b2 +- {Bg[:,0].std():.2f}, b3 +- {Bg[:,1].std():.2f}')
    r = g.miss.values - np.c_[np.ones(len(g)), g.MI + 21] @ rob(np.c_[np.ones(len(g)), g.MI + 21], g.miss.values)[0]
    inn, out = g.x < .5, g.x >= 1; d = np.median(r[inn]) - np.median(r[out]); fd = g.P2[inn].mean() - g.P2[out].mean()
    bi = [np.median(rng.choice(r[inn], inn.sum())) - np.median(rng.choice(r[out], out.sum())) for _ in range(2000)]
    print(f'   inner (x < 0.5, {inn.sum()}) less outer (x > 1, {out.sum()}): {d:+.3f} +- {np.std(bi):.3f}; reading 2 forecasts {fd:+.3f}')
    lo = g.Pi < .1; dl = np.median(r[lo]) - np.median(r[~lo]); fl = g.P3[lo].mean() - g.P3[~lo].mean()
    bl = [np.median(rng.choice(r[lo], lo.sum())) - np.median(rng.choice(r[~lo], (~lo).sum())) for _ in range(2000)]
    print(f'   Pi under 0.1 ({lo.sum()}) less the rest: {dl:+.3f} +- {np.std(bl):.3f}; reading 3 forecasts {fl:+.3f}')
    k = ~lo; p9, _ = rob(A(g[k]), g.miss.values[k]); print(f'   without the 9 galaxies of Pi under 0.1: b3 {p9[3]:+.2f}')
    pb, sb = rob(A(g), g.miss.values); print(f'   brightness slope {pb[1]:+.4f} dex per mag, robust scatter {sb:.3f} (the offset is no mean test: mass-to-light 1 was put in)')

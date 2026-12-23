"""Controls, on misses dealt out again among like discs. The real slope is neither made nor printed."""
from s_1_tools import *
rng = np.random.default_rng(21); d, M = load(); d = put_speed(d, M)
sp = 600 * np.sqrt(d.x); print('discs', len(d), 'lone', int(d.lone.sum()), 'speed: middle %.0f km/s, nine in ten above %.0f, one in ten above %.0f' % tuple(np.percentile(sp, [50, 10, 90])))
print('x with y: r = %.2f; x with the shift of distance: r = %.2f' % (np.corrcoef(d.x, d.y)[0, 1], np.corrcoef(d.x, np.log10(d.Dm / d.Dz))[0, 1]))
n = d[['nx', 'ny', 'nz']].values; from scipy.spatial import cKDTree
f = d.set.isin(['one', 'edge', 'cf4']).values; near = cKDTree(n[f]).query(n[~f])[0] < np.radians(20 / 3600)
print('old discs that are also in the fresh sets (20 arcsec):', int(near.sum()))
a, b = (n[(d.set == s).values] for s in ('oldF', 'oldA')); print('discs in both old sets:', int((cKDTree(a).query(b)[0] < np.radians(20 / 3600)).sum()))
for foot, a0 in FOOT.items():
    P = prepare(d, a0); base = [(p['u'], p['sp'], p['e'] - p['r']) for p in P]; res = {0.: [], P10: [], -P10: []}
    if foot == 'canonical': print({p['name']: len(p['e']) for p in P}, 'kept', sum(len(p['e']) for p in P))
    for t in range(60):
        sh = [shuffle(u, p['g'], rng) for (u, _, _), p in zip(base, P)]
        for q0 in res:
            for p, s, (u, sig, ft) in zip(P, sh, base): p['e'] = ft + s * sig + q0 * p['S'] * p['q'].x.values
            res[q0].append(fit(finish(P), xy)[0][0])
    R = {k: np.array(v) for k, v in res.items()}; z = R[0.]
    print('%-9s shuffled b %+.4f +- %.4f (one draw spreads %.4f); planted +10 per cent (0.0414) back %+.4f = %+.1f per cent, -0.0414 back %+.4f' % (
        foot, z.mean(), z.std() / 60 ** .5, z.std(), (R[P10] - z).mean(), 100 * (10 ** (R[P10] - z).mean() - 1), (R[-P10] - z).mean()), flush=True)

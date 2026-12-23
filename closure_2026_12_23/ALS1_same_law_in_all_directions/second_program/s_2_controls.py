"""Controls on misses dealt out again. No real slope on direction is made or printed."""
from s_1_tools import *
rng = np.random.default_rng(71); d, M = load(); n = sum
print('discs', len(d), '; n . p along the claims: spread', {k: round(float(d['n' + k].std()), 2) for k in CLAIM}, ' within 60 degrees of it', {k: int((d['n' + k] > .5).sum()) for k in CLAIM}, ' more than 120 away', {k: int((d['n' + k] < -.5).sum()) for k in CLAIM})
for foot, a0 in FOOT.items():
    P = prepare(d, a0); base = [(p['u'], p['sp'], p['e'] - p['r']) for p in P]; tab = {t: [] for t in ('none', 'Zhou', 'Chang')}; fr = []
    for t in range(60):
        sh = [shuffle(u, p['g'], rng) for (u, _, _), p in zip(base, P)]
        for t0 in tab:
            for p, s, (u, sig, ft) in zip(P, sh, base):
                p['e'] = ft + s * sig + (0 if t0 == 'none' else CLAIM[t0][1] / L10 * p['S'] * p['q']['n' + t0].values)
            rfs.finish(P); tab[t0].append([L10 * fit(P, cols('n' + k, 'y'))[0][0] for k in CLAIM])
            if t0 == 'none': fr.append(fit(P, cols('nx', 'ny', 'nz', 'y'))[0][:3])
    T = {k: np.array(v) for k, v in tab.items()}; fr = np.array(fr)
    print('%s: nothing planted, D %+.4f +- %.4f (Zhou), %+.4f +- %.4f (Chang); one draw spreads %.3f, %.3f' % (foot, *[f(T['none'][:, i]) for i in (0, 1) for f in (np.mean, lambda v: v.std() / 60 ** .5)], *T['none'].std(0)))
    print('   free parts: mean %s, spread %s, length middle %.3f, 95 per cent %.3f' % (fr.mean(0).round(4), fr.std(0).round(4), *np.percentile(np.linalg.norm(fr, axis=1), [50, 95])))
    print('   planted 0.37 on Zhou back %.3f; planted 0.25 on Chang back %.3f' % (T['Zhou'][:, 0].mean(), T['Chang'][:, 1].mean()), flush=True)

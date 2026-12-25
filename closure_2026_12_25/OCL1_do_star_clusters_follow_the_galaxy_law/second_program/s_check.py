"""Known answers of the formulas and what is on the list (no motion read)."""
from s_lib import *
c = os.environ.get('OCL1B_CACHE'); T = clusters(); S = members(T, c)
print('Plummer Newton 200 suns 3 pc: %.4f (0.1678)' % speed(200, 3, 1, 0, 'plummer'))
a = A0['canonical']; print('deep law ratio, 1e-3 suns 3 pc: %.4f (1)' % (speed(1e-3, 3, 1, a, 'plummer')/np.sqrt(2/9*np.sqrt(G*1e-3*a))))
for k in ('king', 'plummer', 'hernquist'): print(k, 'Newton %.4f law %.4f alt %.4f' % tuple(speed(200, 3, 3, x, k) for x in (0, a, A0['alt'])))
for r in ('raghavan', 'dm', 'opik'): print('doubles', r, '25/50/75/90 hundredth |v| km/s', np.round(bank(r)[2], 3), 'phi at t=2,6:', np.round(cfB(np.array([2., 6.]), r), 3))
print('members inside tidal radius', len(S['cid']), 'clusters', len(np.unique(S['cid'])))
for sm in (True, 'big'):
    ids, sel = choose(T, S, sm); sp = speeds(T, ids); n = np.array([len(x) for x in sel])
    print(sm, 'clusters', len(ids), 'stars', n.sum(), 'types', dict(zip(*np.unique(T['Type'][ids], return_counts=True))), 'middle n %d mass %.0f r50 %.2f rJ/r50 %.2f dist %.0f' % tuple(np.median(x) for x in (n, T['MassJ'][ids], T['r50Jpc'][ids], (T['rJpc']/T['r50Jpc'])[ids], T['dist50'][ids])))
    print('  middle speeds', {k: round(float(np.median(v)), 3) for k, v in sp.items()}, 'Plummer', {k: round(float(np.median(v)), 3) for k, v in speeds(T, ids, kind='plummer').items()})
    nr = np.array([np.sum(np.isfinite(S['RV'][x]) & (S['e_RV'][x] < 5)) for x in sel]); print('  clusters with fewer than 3 RVs:', np.sum(nr < 3))

"""Made-up speeds along the line of sight on the real errors: can the side check tell law from Newton?"""
from s_lib import *
T = clusters(); S = members(T, os.environ.get('OCL1B_CACHE')); has = np.isfinite(S['RV']); rng = np.random.default_rng(11)
for cut, nmin, small in ((1., 10, None), (.5, 8, None), (1.5, 8, True)):
    ids, sel = choose(T, S, small, nmin=nmin, ecut=9, extra=has & (S['e_RV'] < cut)); sp = speeds(T, ids)
    for nm, key, ex in (('law', 'canonical', 0), ('newton', 'newton', 0), ('newton+0.2', 'newton', .2)):
        R = []
        for rep in range(3):
            us, es = [], []
            for i, x, s in zip(ids, sel, sp[key]):
                n = len(x); m = np.nan_to_num(S['Mass50'][x], nan=1.); u = np.hypot(s, ex)*rng.normal(size=n); isd = rng.uniform(size=n) < .3
                v, ev, k = doubles(n, rng, 'dm', m, T['dist50'][i], S['Gmag'][x], True); u += np.where(isd & k & (ev < cut), v, 0); us.append(u+S['e_RV'][x]*rng.normal(size=n)); es.append(S['e_RV'][x])
            c = fitA(us, es, sp, foot=('canonical',), los=True, nboot=60)['canonical']; R.append((c['A'], c['e'], c['f']))
        print('e_RV<%.1f n>=%d %s: clusters %d stars %d | %-10s A +- e (doubles):' % (cut, nmin, 'small' if small else 'all', len(ids), sum(map(len, sel)), nm), '  '.join('%.2f +- %.2f (%.2f)' % r for r in R), flush=True)

"""How much can the looser line-of-sight sample (e_RV<1.5, 8 stars, small clusters) bear? 15 made-up samples per case."""
from s_lib import *
T = clusters(); S = members(T, os.environ.get('OCL1B_CACHE')); has = np.isfinite(S['RV']); rng = np.random.default_rng(21)
for lab, cut, nmin, small, obs in (('small e<1.5', 1.5, 8, True, 1.36), ('all e<1.0', 1., 10, None, .48)):
    ids, sel = choose(T, S, small, nmin=nmin, ecut=9, extra=has & (S['e_RV'] < cut)); sp = speeds(T, ids)
    for A, ks in ((1., 1.), (.5, 1.), (.5, 1.3)):
        R = []
        for rep in range(15):
            us, es = [], []
            for i, x, s in zip(ids, sel, sp['newton']**(1-A)*sp['canonical']**A):
                k0 = len(x); v, ev, k = doubles(k0, rng, 'dm', np.nan_to_num(S['Mass50'][x], nan=1.), T['dist50'][i], S['Gmag'][x], True); e = S['e_RV'][x]
                us.append(s*rng.normal(size=k0)+np.where((rng.uniform(size=k0) < .4) & k & (ev < cut), v, 0)+ks*e*rng.normal(size=k0)); es.append(e)
            c = fitA(us, es, sp, foot=('canonical',), los=True, nboot=25)['canonical']; R.append((c['A'], c['e']))
        R = np.array(R); print('%s: true A %.1f, true RV errors x%.1f: reads %.2f middle, spread %.2f, quoted error %.2f, range %.2f to %.2f; at or above the real %.2f: %d of 15' % (lab, A, ks, np.median(R[:, 0]), R[:, 0].std(), np.median(R[:, 1]), R[:, 0].min(), R[:, 0].max(), obs, np.sum(R[:, 0] >= obs)), flush=True)

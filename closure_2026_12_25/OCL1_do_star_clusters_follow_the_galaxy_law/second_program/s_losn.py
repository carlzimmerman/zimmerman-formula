from s_lib import *
T = clusters(); S = members(T, os.environ.get('OCL1B_CACHE'))
for c in (.3, .5, .7, 1., 1.5, 2.):
    for nm in (8, 10):
        a = [choose(T, S, w, nmin=nm, ecut=9, extra=np.isfinite(S['RV']) & (S['e_RV'] < c)) for w in (True, None)]
        print('e_RV below', c, 'at least', nm, 'small: clusters', len(a[0][0]), 'stars', sum(map(len, a[0][1])), '| all:', len(a[1][0]), sum(map(len, a[1][1])))

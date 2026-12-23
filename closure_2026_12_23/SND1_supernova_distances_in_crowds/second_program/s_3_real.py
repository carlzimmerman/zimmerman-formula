"""The real numbers, with a check by a second route."""
from s_lib import *
from scipy.optimize import least_squares
s = load(); L = s.dropna(subset=['rL']).reset_index(drop=True)
say('beta alone', L, ['rL'], B=4000); say('t alone', s, ['y'], B=4000)
say('beta and t\' together', L, ['rL', 'y'], B=4000); say('t alone, only those with r_L', L, ['y'], B=4000)
print('second route: direct search for the least Huber loss, cut at 3 robust spreads')
for q, cols in ((L, ['rL']), (s, ['y']), (L, ['rL', 'y'])):
    A = np.c_[base(q.d), q[cols].values]; e = q.e.values; sp = 1.
    for _ in range(12):
        o = least_squares(lambda c: (q.r.values-A@c)/e/sp, np.r_[q.r.median(), np.zeros(A.shape[1]-1)], loss='huber', f_scale=3, x_scale='jac', xtol=1e-12, ftol=1e-12)
        v = (q.r.values-A@o.x)/e; sp = 1.4826*np.median(abs(v-np.median(v)))
    print('  ', cols, o.x[3:].round(4), 'robust spread of miss/error', round(sp, 3))

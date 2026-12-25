"""Addendum 1: controls of the reading draw by draw."""
import numpy as np, warnings; warnings.filterwarnings('ignore')
from concurrent.futures import ProcessPoolExecutor
import nlg2_lib as N; L = N.L
WINS = (5., 2.)
def by_draw(y, e, M, r, R2, nc, ex, line=40., cls=1, room=L.ROOM):
    """share of draws that do not refuse; the same excused set is read once."""
    b = L.bound(M, r, R2, cls, room); dw = np.arange(len(y)) >= nc; seen = {}; T = []
    for k in range(ex.shape[1]):
        q = ex[:, k].tobytes()
        if q not in seen:
            keep = np.r_[np.ones(nc, bool), ~ex[:, k]]
            seen[q] = L.T(y[keep], e[keep], b[np.ix_(keep, keep)], dw[keep])[0] if (~ex[:, k]).any() else 0.
        T.append(seen[q])
    T = np.array(T); return float((T <= line).mean()), T
def sky(a):
    mode, seed, exs, apo, w = a
    rg = np.random.default_rng(seed); C = N.clusters(); D = L.dwarfs(); B = C+D; M, r, R, dw = L.arrays(B); e = L.errs(B); nc = len(C); ex = exs[w]
    Mt = np.exp(M+np.log(10)*.15*rg.standard_normal(len(M))); rt = np.exp(r+np.log(10)*.05*rg.standard_normal(len(M)))
    y = np.log(L.speed(Mt, rt, np.exp(R), L.nus()['simple'], 1.2e-10))
    if mode == 'torn': up = ex[:, rg.integers(ex.shape[1])]
    else: up = np.zeros(len(D), bool); up[rg.choice(len(D), 18, replace=False)] = True
    y[nc:] += np.log(5)*up; y += e*rg.standard_normal(len(y)); R2 = R.copy(); R2[nc:] = np.maximum(R[nc:], np.log(apo))
    return mode, w, by_draw(y, e, M, r, R2, nc, ex[:, ::4])[0]
if __name__ == '__main__':
    D = L.dwarfs(); exs = {}
    for w in WINS:
        D2 = [dict(d, r=d['r']*w/5) for d in D]; c = N.clock(D2); exs[w] = c['draws']; apo = c['apo']
        print('window %g r/S: excused in a draw %.1f (least %d, most %d); random moments %.1f' % (w, c['excused'].sum(), c['draws'].sum(0).min(), c['draws'].sum(0).max(), c['share'].sum()))
    jobs = [('torn', 700+k, exs, apo, w) for w in WINS for k in range(100)]+[('random', 1900+k, exs, apo, w) for w in WINS for k in range(40)]
    with ProcessPoolExecutor(5) as q: res = list(q.map(sky, jobs, chunksize=2))
    for w in WINS:
        for m in ('torn', 'random'):
            z = np.array([x[2] for x in res if x[0] == m and x[1] == w]); print('window %g, %s: SHUT in %d of %d skies, OPEN in %d' % (w, 'one draw really torn' if m == 'torn' else '18 random dwarfs too fast', (z <= .01).sum(), len(z), (z > .05).sum()))

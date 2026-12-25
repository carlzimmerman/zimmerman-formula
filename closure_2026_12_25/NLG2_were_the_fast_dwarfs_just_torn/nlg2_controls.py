"""NLG2 controls. The real speeds enter only through the length of each dwarf's window."""
import numpy as np, warnings; warnings.filterwarnings('ignore')
from concurrent.futures import ProcessPoolExecutor
import nlg2_lib as N; L = N.L
def sky(a):
    mode, seed, ex, apo = a
    rg = np.random.default_rng(seed); C = N.clusters(); D = L.dwarfs(); B = C+D; M, r, R, dw = L.arrays(B); e = L.errs(B)
    Mt = np.exp(M+np.log(10)*.15*rg.standard_normal(len(M))); rt = np.exp(r+np.log(10)*.05*rg.standard_normal(len(M)))
    y = np.log(L.speed(Mt, rt, np.exp(R), L.nus()['simple'], 1.2e-10)); nc = len(C); up = np.zeros(len(D), bool)
    if mode == 'torn': up = np.array(ex)
    else: up[rg.choice(len(D), 18, replace=False)] = True
    y[nc:] += np.log(5)*up; y += e*rg.standard_normal(len(y)); keep = np.r_[np.ones(nc, bool), ~np.array(ex)]
    R2 = R.copy(); R2[nc:] = np.maximum(R[nc:], np.log(apo))
    b = L.bound(M, r, R2, 1)[np.ix_(keep, keep)]
    return mode, L.chance(y[keep], e[keep], b, dw[keep], 1000, seed+1, stop=5)[3]
if __name__ == '__main__':
    # 1: a planted orbit in the main pull, started at its nearest approach 700 million years ago
    X = np.array([[[30., 0, 0]]]); V = np.array([[[0, 300., 60.]]]); x, v = X.copy(), V.copy(); h = 0.1*N.KM
    for k in range(7000):
        a = -(N.vc2(np.linalg.norm(x, axis=-1), 'main')/(x**2).sum(-1))[..., None]*x; v = v+.5*h*a; x = x+h*v
        a = -(N.vc2(np.linalg.norm(x, axis=-1), 'main')/(x**2).sum(-1))[..., None]*x; v = v+.5*h*a
    t, R, w = N.back(x, v, 'main', T=1000.); print('control 1: planted nearest approach 30.00 kpc, 700 Myr ago; found %.2f kpc at %.0f Myr, from energy and spin %.2f' % (R.min(), t[np.argmin(R[:, 0, 0])], N.nearest(x, v, 'main')[0, 0]))
    D = L.dwarfs()
    for p in N.PULLS:
        c = N.clock(D, p); print('   pull %-5s worst energy drift %.1e of the circular speed squared; excused %d of %d' % (p, c['drift'], (c['excused'] >= .05).sum(), len(D)))
        if p == 'main': m = c
    ex = tuple(m['excused'] >= .05); apo = tuple(m['apo'])
    with ProcessPoolExecutor(4) as q: res = list(q.map(sky, [('torn', 500+k, ex, apo) for k in range(100)]+[('random', 900+k, ex, apo) for k in range(40)], chunksize=2))
    for md in ('torn', 'random'):
        z = np.array([x[1] for x in res if x[0] == md]); print('control %s: chance below 1 in 1,000 in %d of %d skies, below 1 in 100 in %d' % ('2, the excused really torn' if md == 'torn' else '3, 18 random dwarfs five times too fast', (z < .001).sum(), len(z), (z < .01).sum()))

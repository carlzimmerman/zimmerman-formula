"""Mended slopes of width with mass and size (the first fit began at exactly 0 and never moved). usage: s_slope.py"""
import sys; sys.argv = [sys.argv[0]]
from s_mock import *
from s_lib import _x, _w
from scipy.optimize import minimize
n = len(ids); a, b = np.log10(T['MassJ'][ids]), np.log10(T['r50Jpc'][ids]); X = np.stack([np.ones(n), a-a.mean(), b-b.mean()], 1); Y = np.arange(n)[:, None]
def run(nm, us, es, nb):
    L = fitA(us, es, sp, nboot=0)['L']
    def nll(p, w):
        q = np.clip(((X@p[:3])[:, None]+np.exp(p[3])*_x-LS[0])/(LS[1]-LS[0]), 0, 79.99); j = q.astype(int); f = q-j; y = L[Y, j]*(1-f)+L[Y, j+1]*f; t = y.max(1); return -np.sum(w*(t+np.log((np.exp(y-t[:, None])*_w).sum(1))))
    def f(w, p0):
        p0 = np.array(p0); r = minimize(nll, p0, args=(w,), method='Nelder-Mead', options=dict(initial_simplex=np.vstack([p0]+[p0+.2*np.eye(4)[k] for k in range(4)]), maxiter=1000, fatol=.003, xatol=.001)); return r.x, r.fun
    R = [f(np.ones(n), p) for p in ([-.5, .3, -.1, -1.8], [-.3, .1, -.6, -2.5], [-.8, .6, .3, -1.2])]; k = int(np.argmin([r[1] for r in R])); rg = np.random.default_rng(4)
    bs = np.std([f(np.bincount(rg.integers(0, n, n), minlength=n), R[k][0])[0] for _ in range(nb)], 0)
    print('%-22s mass %.3f +- %.3f  size %.3f +- %.3f | from the three starts (mass, size, misfit): %s' % (nm, R[k][0][1], bs[1], R[k][0][2], bs[2], ' '.join('(%.3f, %.3f, %.2f)' % (r[0][1], r[0][2], r[1]) for r in R)), flush=True)
for s in (1, 2):
    for t in ('newton', 'law'): us, es, _ = make(np.random.default_rng(500+s), t); run('made-up %s %d' % (t, s), us, es, 30)
us, es, _ = make(np.random.default_rng(503), 'newton', extra=.2); run('made-up newton + 0.2', us, es, 30)
S = members(T, os.environ.get('OCL1B_CACHE')); O = [across(S, x, T['dist50'][i]) for i, x in zip(ids, sel)]
run('REAL small clusters', [o['u'] for o in O], [1.1*o['eu'] for o in O], 100)

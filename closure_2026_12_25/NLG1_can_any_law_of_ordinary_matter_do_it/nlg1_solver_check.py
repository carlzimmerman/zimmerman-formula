"""The best-law solver against a second way (dual by bounded L-BFGS) on made-up speeds; and which clusters are left out and why."""
import warnings; warnings.filterwarnings('ignore')
import numpy as np, nlg1_lib as L
from scipy.optimize import minimize
C, miss = L.clusters(); D = L.dwarfs(); B = C+D
M, r, R, dw = L.arrays(B); e = L.errs(B); n = len(M); rg = np.random.default_rng(5); worst = 0
for cls in (1, 2):
    b = L.bound(M, r, R, cls)
    for k in range(4):
        y = np.log(L.speed(np.exp(M), np.exp(r), np.exp(R), L.nus()['simple'], 1.2e-10))+np.log(1+k)*dw+(1+k)*e*rg.standard_normal(n)
        s, chi = L.best(y, e, b)
        I, J = np.nonzero(y[:, None]-y[None]-b+3 > 0); keep = I != J; I, J = I[keep], J[keep]; h = y[I]-y[J]-b[I, J]
        def f(u):
            v = np.bincount(I, u, n)-np.bincount(J, u, n); z = e*e*v
            return 0.5*(v*z).sum()-(u*h).sum(), z[I]-z[J]-h
        o = minimize(f, np.zeros(len(I)), jac=True, method='L-BFGS-B', bounds=[(0, None)]*len(I), options=dict(maxiter=20000, maxfun=40000, ftol=1e-15, gtol=1e-9))
        br = (s[:, None]-s[None]-b)[~np.eye(n, dtype=bool)].max()
        worst = max(worst, abs(chi+2*o.fun)/max(chi, 1)); print('class %d try %d: chi2 %.5f, second way %.5f, largest broken rule %.1e' % (cls, k, chi, -2*o.fun, br))
print('worst relative difference %.1e' % worst)
prof = {}
for ln in open(L.GV, encoding='utf-8'):
    p = ln.rstrip('\n').split('\t')
    if p[-1].strip() == 'RV' and not ln.startswith('#'): prof[p[0].strip()] = prof.get(p[0].strip(), 0)+float(p[2])
print('left out:', {k: int(prof[k]) for k in miss})

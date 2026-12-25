"""Is the solver right?  Against an outside code (scipy L-BFGS-B on the whole dual, every rule kept), on made-up skies only."""
import numpy as np, time, twin_common as t, twin_law as L
from scipy.optimize import minimize
D = t.load_dwarfs(); C, _ = t.load_clusters(); S = t.Set(C+D); n = len(S.y); w = 1/S.e**2
rng = np.random.default_rng(1)
# own law inside class 1?
bad = 0
for _ in range(100000//500):
    q = rng.uniform([np.log(1e2), np.log(1), np.log(.7)], [np.log(1e8), np.log(3e3), np.log(400)], (500, 3)); p = rng.uniform([np.log(1e2), np.log(1), np.log(.7)], [np.log(1e8), np.log(3e3), np.log(400)], (500, 3))
    for l in L.LAWS:
        v = L.lnS(*q.T, *l)-L.lnS(*p.T, *l)
        c = 0.5*(np.maximum(q[:, 0]-p[:, 0], 0)+np.maximum(p[:, 1]-q[:, 1], 0)+np.maximum(q[:, 2]-p[:, 2], 0))
        bad = max(bad, (v-c).max())
print(f"my laws against class 1, 100,000 pairs x 10 laws: largest excess in ln S {bad:.2e} (0 or less, up to rounding, means inside)")
for case, (cls, rm, up) in enumerate([(1, 0.0, 3), (1, t.room(t.HALF), 3), (1, t.room(t.FULL), 3), (2, 0.0, 3), (2, t.room(t.HALF), 6), (1, 0.0, 1)]):
    y = L.lnS(S.lM, S.lr, S.lR, "simple", 1.2, True)+S.e*rng.standard_normal(n)+np.where(S.d, np.log(up), 0)
    c = t.cost(S.lM, S.lr, S.lR, cls, rm); t0 = time.time(); A = t.solve(y, w, c); t1 = time.time()-t0
    off = ~np.eye(n, dtype=bool); r0 = y[:, None]-y[None, :]-c; I, J = np.nonzero(off); r = r0[off]
    def f(l):
        net = np.bincount(I, l, n)-np.bincount(J, l, n); x = y-net/w
        return 0.5*(net**2/w).sum()-l@r, x[J]-x[I]+c[I, J]
    o = minimize(f, np.zeros(len(r)), jac=True, method="L-BFGS-B", bounds=[(0, None)]*len(r), options=dict(maxiter=20000, maxfun=30000, ftol=1e-15, gtol=1e-8, maxcor=30))
    net = np.bincount(I, o.x, n)-np.bincount(J, o.x, n); x = y-net/w; v = (x[I]-x[J]-c[I, J]).max()
    print(f"case {case}: class {cls} room {rm:.3f} dwarfs x{up}: mine chi2 {A['chi2']:.6f} broken {A['viol']:.1e} gap {A['gap']:.1e} rules kept {A['npair']} {t1*1e3:.0f} ms | L-BFGS-B chi2 {(net**2/w).sum():.6f} -2*dual {-2*o.fun:.6f} broken {v:.1e} | largest difference in x {abs(x-A['x']).max():.1e}", flush=True)

"""Step 4c: as 4b, but with only about 0.6 of the pairs true companions (the places alone cannot fix that share).
Never opens a file with real speeds. usage: s4c_mocks_low_share.py canonical|alt"""
import os, sys, time, numpy as np, core as c
from scipy.optimize import minimize
t0 = time.time(); foot = sys.argv[1]; a0 = c.A0[foot]
src = open(os.path.join(c.HERE, 's4b_mocks.py')).read(); exec(src[src.index('def draw'):src.index('NM = 60')])
P = np.load(os.path.join(c.HERE, 'tmp', 'pairs_fresh.npz')); rng = np.random.default_rng(12)
CL = dict(slow=(70, 190), middle=(190, 225), fast=(225, 450)); NM = 60
for nm, (lo, hi) in CL.items():
    S = c.Sample(P, hostcut=(P['h5_S'] > lo) & (P['h5_S'] <= hi) & (P['h5_m'] > 10.9)); w = 1/S.n[S.h]; S.Mb1 = (c.held(S, foot)*10**S.H['m'])[S.h]
    k0 = .1                                       # companions 1.1 times the unrelated at 150 kpc
    def nll(p):
        if not -.2 < p[0] < 2.5: return 1e9
        K = np.exp(k0 + 1.*(S.m - 11.2)); x = K*(S.R/c.R0)**-p[0]; return -np.dot(w, np.log(x + 1) - np.log(K*c.area(p[0], S.r55, 30, 300, c.CFIB) + c.area(0., S.r55, 30, 300, c.CFIB)))
    b = minimize(nll, [1.2], method='Nelder-Mead').x[0]; x = np.exp(k0 + 1.*(S.m - 11.2))*(S.R/c.R0)**-b; phi = x/(1 + x)
    for q in (1., 3.):
        L, B, F = [], [], []
        for t in range(NM):
            comp = rng.random(len(S.R)) < phi; dv = draw(S, q*S.Mb1, comp, b + 1); f = c.fit(S, dv, S.Mb1, w, a0, start=[np.log(q) + .3, k0 + .3, 1.2, b - .1]); L.append(f['lnq']); B.append(f['b'])
            f2 = c.fit(S, dv, S.Mb1, w, a0, start=[np.log(q) + .3, k0 + .3, 1.2, b - .1, .05], tilt=True) if t < 25 else None
            if f2: F.append(f2['lnq'])
        L = np.array(L); print('%s %-6s share %.2f slope planted %.2f back %.2f +- %.2f | planted q %.0f back %.3f, ratio %.3f +- %.3f, scatter ln q %.3f | with a free tilt of the unrelated: %.3f, scatter %.3f' % (foot, nm, phi.mean(), b, np.mean(B), np.std(B), q, np.exp(L.mean()), np.exp(L.mean())/q, L.std()/np.sqrt(NM), L.std(), np.exp(np.mean(F)), np.std(F)), '%.0f s' % (time.time() - t0))

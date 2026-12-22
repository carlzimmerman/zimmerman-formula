"""Step 6: companion speeds before any law: one Gaussian (redshift errors taken off) plus flat, hosts once; also by star mass, as a histogram, and with two Gaussians."""
import os, json, numpy as np, core as c, real
from scipy.optimize import minimize
P, D = real.load(); sH, mH = P['h5_S'], P['h5_m']; rng = np.random.default_rng(5)
def sig(cut, nd=40, **k):
    S = c.Sample(P, hostcut=cut, **k); dv = D['dv5'][S.idx]; dvk = np.abs(dv) < S.vmax; n = len(S.hu); w = 1/S.n[S.h]
    f = c.fit(S, dv, None, w, 1., free_sigma=True); b = []
    for _ in range(nd):
        mult = np.bincount(rng.integers(0, n, n), minlength=n)[S.pos]; b.append(100*np.exp(c.fit(S, dv, None, w*mult, 1., free_sigma=True, start=f['p'])['lnq']))
    return S, dv, w, f, 100*np.exp(f['lnq']), np.std(b)
edges = np.arange(0, 2001, 100); CL = (('slow', 70, 190), ('middle', 190, 225), ('fast', 225, 450))
for nm, lo, hi in CL:
    S, dv, w, f, s, e = sig((sH > lo) & (sH <= hi) & (mH > 10.9) & (mH < 11.8)); m = mH[S.hu].mean()
    h = np.histogram(np.abs(dv), edges, weights=w)[0]; print('%-6s 10.9-11.8: dispersion %.0f +- %.0f km/s, slope %.2f, companions/unrelated at 150 kpc %.1f, pairs %d, mean log M %.2f' % (nm, s, e, f['b'], np.exp(f['k0']), len(dv), m))
    print('    |dv| per 100 km/s, weighted:', np.round(h, 0).astype(int).tolist())
    # second moment with the wing's level taken off
    bg = h[10:].mean(); x = np.abs(dv); 
    for vm in (400, 600, 800): k = x < vm; tot = w[k].sum() - bg*vm/100; print('    second moment inside %d km/s, flat level from 1000-2000 taken off: %.0f km/s' % (vm, np.sqrt((np.dot(w[k], x[k]**2) - bg*vm/100*vm**2/3)/tot - c.EPAIR**2)), end='')
    print()
    # two Gaussians plus flat, places left out
    def nl(p):
        s1, s2 = np.exp(p[0]), np.exp(p[0]) + np.exp(p[1]); a = 1/(1 + np.exp(-p[2])); bb = 1/(1 + np.exp(-p[3])); G = lambda t: np.exp(-x*x/2/t/t)/t/c.SQ2P
        return -np.dot(w, np.log((1 - bb)*(a*G(s1) + (1 - a)*G(s2)) + bb/4000))
    r = min((minimize(nl, [np.log(80), np.log(t), .5, -1.], method='Nelder-Mead', options=dict(maxiter=3000)) for t in (80, 200)), key=lambda r: r.fun); p = r.x; a = 1/(1 + np.exp(-p[2]))
    one = minimize(lambda p: nl([p[0], -9, 9, p[1]]), [5., -1.], method='Nelder-Mead'); s1, s2 = np.exp(p[0]), np.exp(p[0]) + np.exp(p[1])
    print('    two Gaussians: %.0f (share %.2f) and %.0f, rms %.0f, unrelated %.2f; one: %.0f, unrelated %.2f; gain in -2 ln L %.1f' % (s1, a, s2, np.sqrt(a*s1**2 + (1-a)*s2**2 - c.EPAIR**2), 1/(1 + np.exp(-p[3])), np.exp(one.x[0]), 1/(1 + np.exp(-one.x[1])), 2*(one.fun - r.fun)))
print('by star mass:')
for a, b in ((10.6, 10.9), (10.9, 11.1), (11.1, 11.3), (11.3, 11.8)):
    t = '  %.1f-%.1f' % (a, b)
    for nm, lo, hi in CL:
        S, dv, w, f, s, e = sig((sH > lo) & (sH <= hi) & (mH > a) & (mH < b), nd=25); t += '  %s %.0f +- %.0f (%d hosts);' % (nm, s, e, len(S.hu))
    print(t)

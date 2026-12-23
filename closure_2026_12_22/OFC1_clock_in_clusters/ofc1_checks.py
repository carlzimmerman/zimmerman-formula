#!/usr/bin/env python3
"""OFC1 checks (a), (b), (c) on planted clusters, and the sensitivity of P2. No real mass profile enters a D or a beta here:
the real files give gas, stars, listed errors (as fractions) and the table's M500 only.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. information only; adopts nothing; changes no gate word"""
import sys, time
import numpy as np
from ofc1_core import *
t0 = time.time(); C = load(); bad = 0
def noise_null(C, P, a0, rho0, seed):
    """1,000 made-up samples: planted clusters P that share one function, the real errors laid on; returns slopes, mass errors included"""
    rng = np.random.default_rng(seed); q, x = [], []
    for n in C:
        d = dict(P[n], fe=C[n]['fe'], fg=C[n]['fg']); fm, fg, fs = draws(d, rng); g, Mc = cold(d, A0[a0], fm, fg, fs)
        q.append(np.log(P2(g, Mc, rho0)[0])); x.append(np.log(C[n]['M500'])+C[n]['fx']*rng.standard_normal(NDRAW))
    return slope(np.array(x).T, np.array(q).T), np.array(q)
if __name__ == '__main__':
    for F, a0 in A0.items():
        print(f'\n== {F}: a0 = {a0:.1f} km^2/s^2/kpc')
        print('(a) planted standing halo, mu 3.2, own gas and stars, law on: D must be within 0.02 of 0')
        w = 0
        for n, c in C.items():
            d, e, p0 = plant_to_mass(c, a0, quad(3.2), c['R500'], c['M500']); g, Mc = cold(d, a0)
            D, R, mu, DD, XX, MM = P1(g, Mc, 100., 300., c['R200']); j = np.argmin(abs(XX-e))
            w = max(w, D[0], abs(DD[0, j]))
            print(f"   {n:8s} edge {e:6.0f} kpc  D at the edge {DD[0, j]:+.4f}  kindest D {max(D[0], 0):.4f} at {R[0]:5.0f} kpc  mu read there {mu[0]:.3f}  D at 300 kpc {DD[0, 0]:+.2f}, at R200 {DD[0, -1]:+.2f}")
        ok = w < 0.02; bad += not ok; print('   largest |D|', round(w, 4), 'PASS' if ok else 'FAIL')
        print('(b) planted NFW halo, 1e15 and concentration 4: D must be positive')
        c = C['A2142']
        for lab, b in (('with the gas and stars of A2142', 1.), ('without ordinary matter', 1e-9)):
            d = dict(c, M=nfw(1e15, 4., 2060.), gas=c['gas']*b, star=c['star']*b); g, Mc = cold(d, a0); D, R, mu, DD, XX, MM = P1(g, Mc, 100., 300., 2060.)
            ok = D[0] > 0; bad += not ok
            print(f"   {lab}: kindest D {D[0]:+.3f} at {R[0]:.0f} kpc (mu {mu[0]:.2f}); D at 1 Mpc {np.interp(1000., XX, DD[0]):+.3f}, at R200 {DD[0, -1]:+.3f}", 'PASS' if ok else 'FAIL')
        print('(c) twelve planted clusters sharing one other function: beta within 2 errors of 0')
        P, E = king_set(C, a0); xs, q = [], []
        for n, c in C.items():
            e = E[n]; g, Mc = cold(P[n], a0); a, rx = P2(g, Mc, 1e6); q.append(np.log(a[0])); xs.append(np.log(at(P[n]['M'], c['R500'])))
            print(f"   {n:8s} edge {e:6.0f} kpc  M(R500) {np.exp(xs[-1])/1e14:5.2f} (real table {c['M500']/1e14:5.2f}) e14  radius {rx[0]:5.0f} kpc  Q/true {a[0]/(SIG2*(1+RHO1/1e6)):.4f}")
        X5 = np.log([c['M500'] for c in C.values()]); q = np.array(q)
        for r0 in (1e6, 5e5, 2e6):
            nb, qq = noise_null(C, P, F, r0, 11); s = np.nanstd(nb)
            b1 = slope(X5, np.log([P2(*cold(P[n], a0), r0)[0][0] for n in C]))[0]
            if r0 == 1e6: ok = abs(b1) < 2*s; bad += not ok; tag = 'PASS' if ok else 'FAIL'
            print(f"   rho {r0*1e9:.0e}: beta {b1:+.4f}; 1,000 samples mean {np.nanmean(nb):+.3f} scatter {s:.3f} (68 per cent half width {half68(nb):.3f}); draws lost {np.mean(~np.isfinite(qq)):.3f}", tag if r0 == 1e6 else '')
        print(f'   own planted masses instead of the table: beta {slope(np.array(xs), q)[0]:+.3f}')
        rows = []
        for i, (n, c) in enumerate(C.items()):
            d = dict(c, M=nfw(c['M200'], 4., c['R200'])); s = [half68(P1(*cold(d, a0, *draws(d, np.random.default_rng([5, i, k]), mode=m)), 100., 300., c['R200'])[0]) for k, m in enumerate(('smooth', 'common'))]
            D, R, mu, DD, XX, MM = P1(*cold(d, a0), 100., 300., c['R200']); rows.append((max(D[0], 0), max(s), R[0], np.interp(c['R500'], XX, DD[0])))
        r = np.array(rows); e = np.sqrt(max((r[:, 1]**2).sum()/144, r[:, 0].var(ddof=1)/12)+0.04)
        print(f"   what P1 can see: the same twelve as NFW halos of concentration 4: mean kindest D {r[:, 0].mean():.3f} +- {e:.3f} = {r[:, 0].mean()/e:.1f} errors, edges {r[:, 2].min():.0f} to {r[:, 2].max():.0f} kpc; mean D with the edge at R500 {r[:, 3].mean():.2f}")
        qn = []
        for n, c in C.items(): qn.append(np.log(P2(*cold(dict(c, M=nfw(c['M200'], 4., c['R200'])), a0), 1e6)[0][0]))
        bn = slope(X5, np.array(qn))[0]; nb, _ = noise_null(C, P, F, 1e6, 11)
        print(f'   what the test can see: NFW halos of concentration 4 with the real gas and stars would give beta {bn:+.3f} = {bn/np.nanstd(nb):.1f} errors')
    T = clash(); m = clash_mass(); print('\nCLASH clusters', len(T), 'mass found on disk for', sum(re.search(r'\d+', n).group(0) in m for n in T))
    print('CLASH clusters with at least four radii (three shells):', sum(t.shape[1] >= 4 for t in T.values()))
    print('checks failed:', bad, f' seconds {time.time()-t0:.0f}' if '-t' in sys.argv else ''); print(END); sys.exit(1 if bad else 0)

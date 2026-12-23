#!/usr/bin/env python3
"""OFC1, a fault of the main program found AFTER the real run and repaired here; ofc1_real.out is left as it was.
Fault: in A2319 and A644 the cold mass falls below zero far out. There the smoothed logarithm makes a false outermost passage through the stated
density, P2() met that one first, refused it because the mass is not positive, and gave up instead of going on to the true passage near 130 kpc.
So two clusters were lost from P2. Repair: refused passages are skipped and the next one inward is tried. Nothing else is changed. P1 is not touched.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. information only; adopts nothing; changes no gate word"""
import json
import numpy as np
import ofc1_core as K, ofc1_real as OR
from ofc1_core import *
from ofc1_after import own_null
def P2fix(g, Mc, rho0, rmin=45., rmax=2000.):
    y = np.log(np.maximum(Mc, 1.)); f = [savgol_filter(y, SG, 3, deriv=d, delta=DL, axis=-1) for d in (0, 1, 2)]
    with np.errstate(invalid='ignore', divide='ignore'):
        lr = np.where(f[1] > 0, f[0]+np.log(np.maximum(f[1], 1e-9)/(4*np.pi*X3)), -99.); s = f[1]-3+f[2]/f[1]
    k = np.where((X > rmin) & (X < rmax))[0]; q = np.full(len(y), np.nan); rx = q.copy(); l0 = np.log(rho0)
    for i in range(len(y)):
        a = lr[i, k] >= l0
        for v in np.where(a[:-1] & ~a[1:])[0][::-1]:
            j = k[v]
            if np.any(Mc[i, j-HALF:j+HALF+2] <= 0): continue                      # the repair: go on inward
            t = (lr[i, j]-l0)/(lr[i, j]-lr[i, j+1]); si = s[i, j]*(1-t)+s[i, j+1]*t; gi = g[i, j]*(1-t)+g[i, j+1]*t
            if si < -0.05: rx[i] = np.exp(L[j]+t*DL); q[i] = gi*rx[i]/-si
            break
    return q, rx
if __name__ == '__main__':
    OR.P2 = P2fix; C = load(); CN = load(col='M_NFW'); CH = load(gas_r='header'); out = {}
    with open(os.path.join(HERE, 'ofc1_p2fix.out'), 'w') as f:
        def P(*a): s = ' '.join(map(str, a)); print(s, flush=True); f.write(s+'\n'); f.flush()
        P('OFC1 P2 with the lost clusters back (fault found after the real run)')
        for F, a0 in A0.items():
            P('\n==', F); PL = king_set(C, a0)[0]; o = out[F] = {}; no19 = [n for n in NAMES if n != 'A2319']
            S2 = {n: dict(c, star=2*c['star']) for n, c in C.items()}
            for lab, CC, r0, nn, m in (('P2 of the page, 1e15', C, 1e6, NAMES, 'M500'), ('stars twice as heavy', S2, 1e6, NAMES, 'M500'), ('without A2319', C, 1e6, no19, 'M500'), ('only the 7 with measured stars', C, 1e6, STARS, 'M500'),
                                       ('NFW column', CN, 1e6, NAMES, 'M500'), ('at 5e14', C, 5e5, NAMES, 'M500'), ('at 2e15', C, 2e6, NAMES, 'M500'), ('gas radii by the file header (no vote)', CH, 1e6, NAMES, 'M500'), ('against M200 (no vote)', C, 1e6, NAMES, 'M200')):
                r = OR.p2_word(CC, PL, F, r0, nn, mass=m); v = own_null(CC, F, r, nn); o[lab] = dict(r, own=v)
                P(f"  {lab:40s} beta {r['beta']:+.3f} +- {r['err']:.3f} = {r['sig']:.1f} errors, n {r['n']} -> {r['word']:11s} | no vote: own errors {v['err_own']:.3f} = {v['sig_own']:.1f}; real scatter {r['scatter_err']:.3f} = {v['sig_scatter']:.1f}; one out {v['one_out'][0]:+.2f} to {v['one_out'][1]:+.2f}; one value for all: chi2 {v['chi2_one_value']:.0f} for {v['dof']}")
                if lab.startswith('P2 of'): P('     '+'; '.join(f"{n} sqrt(Q) {np.sqrt(r['Q'][n]):.0f} km/s at {r['r'][n]:.0f} kpc ({r['sQ'][n]:.2f})" for n in nn))
        P('\n'+END)
    json.dump(out, open(os.path.join(HERE, 'ofc1_p2fix.json'), 'w'), indent=1, default=float)

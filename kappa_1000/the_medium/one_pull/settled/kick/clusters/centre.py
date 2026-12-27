"""After the lines, no vote: the innermost tens of kpc of measured clusters, where at 300 km/s the law can still be on. python3 -W ignore centre.py -> ln(measured pull / the law on the ordinary matter), and the same for ordinary gravity with a standard cold halo"""
import sys
sys.argv = ['x', 'no']; import numpy as np; from clusters import *; from astropy.io import fits
rows = {}; TOP = 1.3 * .1 * (.674 * .1022712)**2 * 3.06601e5**2 / 4      # a place at rest gives up when (whole pull with the law on) times (cold pull counted) passes this: the clock's own limit in ../kick.c
for l in open(DAT / 'clash_rar_tian2020_fig2.tsv'):
    w = [x.strip() for x in l.rstrip('\n').split('\t')]
    if not l.startswith('#') and len(w) >= 7 and w[0].isdigit(): rows.setdefault(w[1], []).append([float(x) for x in w[2:7]])
for f, a in A0.items():
    A, B, r0, W = [], [], [], []
    for n, q in rows.items():
        q = np.array(sorted(q)); r, gb, g = q[0, 0], 10**q[0, 1] / ACC, 10**q[0, 2] / ACC; R = q[-1, 0]; m = 10**q[-1, 1] / ACC * R * R / G; c = nfw(r, SH * m, R, 3 * R / 1100); A.append(math.log(g / law(gb, a))); B.append(math.log(g / (gb + G * c / r**2))); r0.append(r); W.append(law(gb, a) * (g - gb) / TOP)
    s = lambda d: f'{np.mean(d):+.2f} +- {np.std(d, ddof=1) / math.sqrt(len(d)):.2f}'; print(f'[{f}] {len(A)} clusters by light at {min(r0):.0f} to {max(r0):.0f} kpc: law on {s(A)}, ordinary gravity with a standard cold halo {s(B)}; strain over the clock\'s limit: median {np.median(W):.2f}, over 1 in {sum(w > 1 for w in W)}')
    A, B, W = [], [], []; T = gas(); J = {n: t for n, t in T.items() if t['st'] is not None}
    for n, t in J.items():
        p = DAT / 'xcop' / n; x = lambda fn, k, c: np.array(fits.open(p / f'{n}_{fn}.fits')[k].data[c], float); r = 50.; mb = li(r, x('fgas_profile', 1, 'RADIUS') * t['R'], x('fgas_profile', 1, 'MGAS')) + li(r, x('mstar', 2, 'RADIUS'), x('mstar', 2, 'MSTAR')); M = li(r, x('hydro_mass', 1, 'RADIUS'), x('hydro_mass', 1, 'M_FORW')); c = nfw(r, SH * t['Mb'][-1], t['R'], 3.); A.append(math.log(G * M / r**2 / law(G * mb / r**2, a))); B.append(math.log(M / (mb + c))); W.append(law(G * mb / r**2, a) * G * (M - mb) / r**2 / TOP)
    print(f'[{f}] {len(A)} clusters by gas at 50 kpc: law on {s(A)}, ordinary gravity with a standard cold halo {s(B)}; strain over the clock\'s limit: median {np.median(W):.2f}, over 1 in {sum(w > 1 for w in W)}')
    Q = np.array([law(G * t['Mb'] / t['r']**2, a) * G * (t['M'] - t['Mb']) / t['r']**2 / TOP for t in T.values()]); print(f'[{f}] a patch with the law on further out, strain over the limit, median of 12 clusters, at .1 .2 .3 .5 .7 1 of R500: ' + ' '.join(f'{x:.2f}' for x in np.median(Q, 0)))

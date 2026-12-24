"""HOP4 addendum A, beside: how far apart the two bodies of stars are at the end. Runs of the vote and the control once more, same seeds, with every bit written out.
python3 -u hop4a_apart.py PROCS -> hop4a_apart.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, subprocess, sys
import numpy as np
from multiprocessing.pool import ThreadPool
from hop4a_run import PAIR, A0, halo, E
H = os.path.dirname(os.path.abspath(__file__)); J = [(f, m, r, h, one) for m, r, h in (('1e10', 'equal', 10), ('1e11', 'equal', 10), ('1e11', 'equal', 4), ('1e10', 'equal', 4), ('3e11', 'three', 4)) for one in (0, 1) for f in A0]
def go(j):
    f, m, r, h, one = j; a, b = PAIR[m, r]; n = '%s/apart_%s_%s_%s_%d_%d.txt' % (E, f, m, r, h, one)
    if not os.path.exists(n):
        subprocess.run(['nice', '-n', '2', E + '/hop4a', 't=%.3f' % (15 * (float(m) / 1e11) ** .25), 'box=7', 'ctr=1', 'last=.2', 'one=%d' % one, 'prof=' + n + '.part', 'm1=' + a, 'm2=' + b, 'f1=' + halo(f, a, h), 'f2=' + halo(f, b, h), A0[f]], capture_output=True, env={**os.environ, 'VECLIB_MAXIMUM_THREADS': '1'}); os.rename(n + '.part', n)
def peak(z, R, w):
    c = np.median(z)
    for _ in range(30):
        k = (z - c) ** 2 + R ** 2 < w * w
        if k.sum() < 100: break
        c = z[k].mean(); w *= .8
    return c
if __name__ == '__main__':
    with ThreadPool(int(sys.argv[1])) as p: p.map(go, J, chunksize=1)
    O = []
    for f, m, r, h, one in J:
        d = np.loadtxt('%s/apart_%s_%s_%s_%d_%d.txt' % (E, f, m, r, h, one)); R, z, k, fc, home = d[:, 0], d[:, 1], d[:, 5], d[:, 6] > 0, d[:, 8]; s = [(k == 0) & (home == q) for q in (1, 2)]; w = {'1e10': 48, '1e11': 150, '3e11': 260}[m]
        c = [peak(z[x], R[x], w) for x in s]; O.append('%-9s %s %-5s history %-2d %s: the two bodies of stars %.0f kpc apart (thickest places); half of the stars of the first lie within %.0f kpc of its middle, of the second within %.0f; calm charge within 0.2 R of the first %.3f, of the second %.3f of all' % (f, m, r, h, 'law on record' if one else 'the rule     ', abs(c[0] - c[1]), *[np.median(np.hypot(R[x], z[x] - q)) for x, q in zip(s, c)], *[(np.hypot(R[(k > 0) & fc], z[(k > 0) & fc] - q) < .2 * w).sum() / (k > 0).sum() for q in c])); print(O[-1])
    O.append('HOP4; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled'); open(H + '/hop4a_apart.out', 'w').write('\n'.join(O) + '\n')

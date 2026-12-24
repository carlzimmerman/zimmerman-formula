"""HOP4 D24, beside, no vote: OWH3's start in HOP4's program. python3 -u hop4a_start.py PROCS -> hop4a_start.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, re, subprocess, sys
import numpy as np
from multiprocessing.pool import ThreadPool
from hop4a_run import A0, halo, E
H = os.path.dirname(os.path.abspath(__file__)); G = 4.49852e-6; M = 5e9
def made(f, w):
    """a calm halo at rest on the law out to R, warmth w v^2: r v L m f u st, 6000 equal shells"""
    n = '%s/made_%s_%s.txt' % (E, f, w); src = open(H + '/hop4a.c').read(); assert 'Y0/(1+Y0)' in src
    a = float(A0[f].split('=')[1]) * 3.15576e16 ** 2 / 3.08568e19; ah = float(LEN); hern = lambda r: M * (r / (r + ah)) ** 2; y0 = .08 ** 2 / 1.08; R = 1.
    for _ in range(300): R = (G * hern(R) / (a * y0)) ** .5
    r = R * np.logspace(-4, 0, 20001); y = G * hern(r) / (a * r * r); g = .5 * (y + np.sqrt(y * y + 4 * y)); Mc = g / (1 + g) * a * r * r / G; Mc = np.maximum.accumulate(Mc); q = (np.arange(6000) + .5) / 6000 * Mc[-1]
    np.savetxt(n, np.column_stack([np.interp(q, Mc, r), 0 * q, 0 * q, 0 * q + Mc[-1] / 6000, 0 * q + 1, 0 * q + w * (G * M * a) ** .5, 0 * q + 2]), fmt='%.9g'); return n, R, Mc[-1] / M
LEN = 4 / (1 + 2 ** .5); J = [(f, s) for s in ('lean', 'warm', 'cut') for f in A0]
def go(j):
    f, s = j; F = halo(f, '5e9', 4) if s == 'cut' else made(f, {'lean': .5, 'warm': .8}[s])[0]
    o = subprocess.run([E + '/hop4a', 't=6.5', 'box=7', 'ctr=1', 'last=.1538', 'm1=5e9', 'm2=5e9', 'f1=' + F, 'f2=' + F, A0[f]] + (['cut=1'] if s == 'cut' else []), capture_output=True, text=True, env={**os.environ, 'VECLIB_MAXIMUM_THREADS': '1'}).stdout
    d = dict(re.findall(r'(\S+?)=(\S+)', [l for l in o.split('\n') if l.startswith('RUN')][-1])); r = [float(q) for q in d['r'].split(',')]; lm = [float(q) for q in d['lm'].split(',')]; k = [i for i in range(11) if r[i] < .6 * r[-1]]; w = max(k, key=lambda i: abs(lm[i]))
    return '%-9s 1e10 equal, start %s: never went over %.4f; worst up to R/2 %+.3f at %.1f kpc; at 2 kpc %+.3f; at R %+.3f; books %s' % (f, s, float(d['lesser']), lm[w], r[w], lm[0], lm[-1], d['stray'])
if __name__ == '__main__':
    O = []
    for f in A0: print(f, 'made halo: R %.1f kpc, calm over ordinary %.2f' % made(f, .5)[1:])
    if len(sys.argv) < 2: sys.exit()
    with ThreadPool(int(sys.argv[1])) as p:
        for l in p.imap(go, J): print(l, flush=True); O.append(l)
    O.append('HOP4 D24, beside; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled'); open(H + '/hop4a_start.out', 'w').write('\n'.join(O) + '\n')

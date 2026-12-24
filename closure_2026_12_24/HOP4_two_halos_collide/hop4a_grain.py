"""HOP4 D22, beside, no vote: does the share that never goes over depend on the number of bits? python3 -u hop4a_grain.py PROCS -> hop4a_grain.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, re, subprocess, sys
from multiprocessing.pool import ThreadPool
from hop4a_run import A0, halo, E
H = os.path.dirname(os.path.abspath(__file__)); J = [(f, n, s) for n, S in ((8000, (1, 2, 3)), (80000, (1,))) for s in S for f in A0]
def go(j):
    f, n, s = j; x = ['nc=8000', 'ns=8000'] if n == 8000 else []
    o = subprocess.run([E + '/hop4a', 't=6.5', 'box=7', 'ctr=1', 'last=.1538', 'seed=%d' % s, 'm1=5e9', 'm2=5e9', 'f1=' + halo(f, '5e9', 4), 'f2=' + halo(f, '5e9', 4), A0[f]] + x, capture_output=True, text=True, env={**os.environ, 'VECLIB_MAXIMUM_THREADS': '1'}).stdout
    d = dict(re.findall(r'(\S+?)=(\S+)', [l for l in o.split('\n') if l.startswith('RUN')][-1])); r = [float(q) for q in d['r'].split(',')]; lm = [float(q) for q in d['lm'].split(',')]; k = [i for i in range(11) if r[i] < .6 * r[-1]]; w = max(k, key=lambda i: abs(lm[i]))
    return '%-9s 1e10 equal history 4, %6d calm bits, seed %d: never went over %.4f; worst up to R/2 %+.3f at %.1f kpc; at 2 kpc %+.3f; books %s' % (f, n, s, float(d['lesser']), lm[w], r[w], lm[0], d['stray'])
if __name__ == '__main__':
    O = []
    with ThreadPool(int(sys.argv[1])) as p:
        for l in p.imap(go, J): print(l, flush=True); O.append(l)
    O.append('HOP4 D22, beside; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled'); open(H + '/hop4a_grain.out', 'w').write('\n'.join(O) + '\n')

"""PWO1, beside, no vote (FROZEN_CRITERIA.md section 4): ordinary halos of the same program, never pushed, in the same twelve histories, held against the same line. python3 -B pwo1_ordinary.py run [workers]; then grade -> pwo1_ordinary.out
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import fcntl, os, re, subprocess, sys
import numpy as np
from concurrent.futures import ThreadPoolExecutor
import pwo1_gal as g
LOG = g.E + '/ordinary.txt'; done = lambda: dict(l.rstrip('\n').split('\t') for l in open(LOG)) if os.path.exists(LOG) else {}
def one(x):
    f, M, i = x; k = '%s|%g|%d' % x
    if k in done(): return
    r, a, (tg, tau) = g.HI[i]; o = subprocess.run(['nice', '-n', '12', g.E + '/halo', 'mb=%g' % M, 'n=%d' % (6000 if r == 20 else 12000), 'loose=0', 'own=2', 'k=0', 'free=1', 'q=.15', 'wb=900', 'a0=%g' % g.A0[f], 'rat=%g' % r, 'aa=%g' % a, 'tg=%g' % tg, 'tau=%g' % tau], capture_output=True, text=True).stdout; l = re.findall(r' lm=([-+0-9.,e]+)', o)
    if not l: print('NOTHING FROM', k, o[-200:], flush=True); return
    with open(LOG, 'a') as h: fcntl.flock(h, 2); h.write(k + '\t' + l[-1] + '\n')
    print(k, l[-1][:60], flush=True)
if __name__ == '__main__':
    A = [(f, M, i) for f in g.A0 for M in g.MM for i in range(12)]
    if sys.argv[1] == 'run':
        with ThreadPoolExecutor(int(sys.argv[2]) if len(sys.argv) > 2 else 4) as p: list(p.map(one, A))
        print('done')
    else:
        D = done(); OUT = []; say = lambda x='': (print(x), OUT.append(x)); say('PWO1, beside: ordinary halos of the same program (never pushed) in the same twelve histories: within 0.10 dex of the law at eleven radii?')
        for f in g.A0:
            for M in g.MM:
                v = [D.get('%s|%g|%d' % (f, M, i)) for i in range(12)]; w = [[float(q) for q in x.split(',')] if x else None for x in v]
                if any(x is None for x in w): say('  %-9s %.0e: %d of 12 run' % (f, M, sum(x is not None for x in w))); continue
                w = np.array(w); on = abs(w).max(1) <= .1; md = lambda z: ' '.join('%+.2f' % np.median(z[:, k]) for k in (0, 6, 9, 10)); say('  %-9s %.0e: on the law %d of 12 (supply 20 %d, supply 60 %d); middle miss, dex, at 2 kpc, R/4, R/2, R: supply 20 %s; supply 60 %s; spread over the twelve at R/2 %.2f' % (f, M, on.sum(), on[:6].sum(), on[6:].sum(), md(w[:6]), md(w[6:]), w[:, 9].std()))
        say('PWO1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled'); open(g.H + '/pwo1_ordinary.out', 'w').write('\n'.join(OUT) + '\n')

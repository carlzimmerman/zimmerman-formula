"""HOP4 addendum B, known answer: hop4c (addendum A's program with extra lines) against hop4a on a short fall. python3 hop4c_check.py -> hop4c_check.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, subprocess
from multiprocessing.pool import ThreadPool
from hop4a_run import A0, halo, E
H = os.path.dirname(os.path.abspath(__file__))
def go(j):
    b, f, one = j; return subprocess.run([E + '/' + b, 't=0.9', 'box=7', 'ctr=1', 'last=.2', 'one=%d' % one, 'nc=20000', 'ns=8000', 'm1=2.5e10', 'm2=7.5e10', 'f1=' + halo(f, '2.5e10', 4), 'f2=' + halo(f, '7.5e10', 4), A0[f]], capture_output=True, text=True, env={**os.environ, 'VECLIB_MAXIMUM_THREADS': '1'}).stdout
J = [(b, f, o) for f in A0 for o in (0, 1) for b in ('hop4a', 'hop4c')]
with ThreadPool(8) as p: R = p.map(go, J)
O = []
for i in range(0, 8, 2):
    a, c = [[l for l in x.split('\n') if l.startswith('RUN')][0] for x in R[i:i + 2]]; n = [l for l in R[i + 1].split('\n') if l.startswith('B ')]
    O.append('%s %s, %s: %d readings, %s' % ('PASS' if a == c else 'FAIL', J[i][1], 'law on record' if J[i][2] else 'the rule', len(n), 'every printed digit the same' if a == c else 'differ')); print(O[-1]); print('   last line:', n[-1][:170])
O += ['ALL PASS' if all(o.startswith('PASS') for o in O) else 'NOT ALL PASS', 'HOP4 addendum B; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled']; open(H + '/hop4c_check.out', 'w').write('\n'.join(O) + '\n')

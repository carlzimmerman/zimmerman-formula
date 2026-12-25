"""HOP4 D30: Andromeda's clock (addendum B) at a speed a real pair can have had, 0.80 of the speed of escape, and the eight falls of 1e11 Msun at 0.60. python3 -u hop4d.py run PROCS; python3 -B hop4d.py -> hop4d.out
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, re, subprocess, sys
from multiprocessing.pool import ThreadPool
from hop4a_run import A0, halo, E, W, PAIR as P2
from hop4c_run import PAIR, J
from hop4c_grade import read
H = os.path.dirname(os.path.abspath(__file__)); name = lambda j, half=False: '%s/clock80_%s_%s_%d_%s%s.txt' % (E, j[0], j[1], j[2], 'law' if j[3] else 'rule', '_half' if half else ''); six = lambda j: E + '/six_%s_%s_%s_%d.txt' % j
def run(n, prog, x):
    if os.path.exists(n): return
    with open(n + '.part', 'w') as o: subprocess.run(['nice', '-n', '2', E + '/' + prog, 'box=7', 'ctr=1', 'last=.2'] + x, stdout=o, check=True, env={**os.environ, 'VECLIB_MAXIMUM_THREADS': '1'})
    os.rename(n + '.part', n)
def clock(j, half=False): f, s, h, one = j; a, b = PAIR[s]; run(name(j, half), 'hop4c', ['t=5', 'orb=.8', 'one=%d' % one, 'm1=' + a, 'm2=' + b, 'f1=' + halo(f, a, h), 'f2=' + halo(f, b, h), A0[f]] + (['dt=.00075'] if half else []))
def fall(j): f, m, r, h = j; a, b = P2[m, r]; run(six(j), 'hop4a', ['t=15', 'orb=.6', 'm1=' + a, 'm2=' + b, 'f1=' + halo(f, a, h), 'f2=' + halo(f, b, h), A0[f]])
def grade():
    import numpy as np
    O = []; say = lambda s: (print(s), O.append(s))
    for f in A0:
        for one in (1, 0):
            on = []
            for j in [j for j in J if j[0] == f and j[3] == one and os.path.exists(name(j))]:
                r = read(name(j)); w = ''
                if r['books'] > .03 and os.path.exists(name(j, True)): r = read(name(j, True)); w = ' (half the step)'
                ok = None if r['books'] > .03 else bool(abs(r['e2']) <= .1); on.append(ok)
                say('  %-9s %-13s share %s history %-2d %s: 1, 2, 3 billion years after the crash %+.3f %+.3f %+.3f; losing mark %.3f; crash at %.2f; books %.3f%s' % (f, 'law on record' if one else 'the rule', j[1], j[2], {True: 'IN TIME', False: 'OFF', None: 'NO READING'}[ok], r['e1'], r['e2'], r['e3'], r['les'], r['crash'], r['books'], w))
            say('  ANDROMEDA AT 0.80, %s, %s: %d of %d in time' % (f, 'law on record' if one else 'the rule', sum(o is True for o in on), len(on)))
        v = [(j, dict(re.findall(r'(\S+?)=(\S+)', open(six(j)).read().strip().split('\n')[-1]))) for j in W if j[0] == f and os.path.exists(six(j))]
        say('  EIGHT FALLS AT 0.60, %s, the rule: %d of %d on the law; %s' % (f, sum(d['OK'] == '1' for _, d in v), len(v), '; '.join('%s %d %+.3f at %s, left %s, books %s' % (j[2], j[3], float(d['worst']), d['at'], d['lesser'], d['stray']) for j, d in v)))
    say('HOP4; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled'); open(H + '/hop4d.out', 'w').write('\n'.join(O) + '\n')
if __name__ == '__main__':
    if sys.argv[1:2] == ['run']:
        with ThreadPool(int(sys.argv[2])) as p:
            r = [p.apply_async(clock, (j,)) for j in sorted(J, key=lambda j: j[3])] + [p.apply_async(fall, (j,)) for j in W]; [q.get() for q in r]
            p.map(lambda j: clock(j, True), [j for j in J if read(name(j))['books'] > .03], chunksize=1)
    grade()

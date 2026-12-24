"""HOP4 addendum B's falls. python3 -u hop4c_run.py PROCS [half] -> _external_data/hop4/clock_*.txt; half: again with half the step where the books stray past 3 per cent. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, subprocess, sys
from multiprocessing.pool import ThreadPool
from hop4a_run import A0, halo, E
PAIR = {'0.25': ('2.5e10', '7.5e10'), '0.15': ('1.5e10', '8.5e10')}; J = [(f, s, h, one) for one in (0, 1) for s in PAIR for h in (4, 10) for f in A0]
name = lambda j, half=False: '%s/clock_%s_%s_%d_%s%s.txt' % (E, j[0], j[1], j[2], 'law' if j[3] else 'rule', '_half' if half else '')
def go(j, half=False):
    f, s, h, one = j; a, b = PAIR[s]; n = name(j, half)
    if os.path.exists(n): return
    with open(n + '.part', 'w') as o: subprocess.run([E + '/hop4c', 't=4.4', 'box=7', 'ctr=1', 'last=.2', 'one=%d' % one, 'm1=' + a, 'm2=' + b, 'f1=' + halo(f, a, h), 'f2=' + halo(f, b, h), A0[f]] + (['dt=.00075'] if half else []), stdout=o, env={**os.environ, 'VECLIB_MAXIMUM_THREADS': '1'})
    os.rename(n + '.part', n)
if __name__ == '__main__':
    half = 'half' in sys.argv
    if half:
        from hop4c_grade import read
        J = [j for j in J if read(name(j))['books'] > .03]
    with ThreadPool(int(sys.argv[1])) as p: p.map(lambda j: go(j, half), J, chunksize=1)

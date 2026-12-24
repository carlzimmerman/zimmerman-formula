"""HOP4 addendum B, D27, sabotage: nobody may go over. python3 -u hop4c_nogo.py PROCS -> hop4c_nogo.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, subprocess, sys
from multiprocessing.pool import ThreadPool
from hop4a_run import A0, halo, E
from hop4c_run import PAIR
from hop4c_grade import read, H
J = [(f, s) for f in A0 for s in PAIR]; name = lambda j: '%s/clock_%s_%s_4_nogo.txt' % (E, *j)
def go(j):
    f, s = j; a, b = PAIR[s]; n = name(j)
    if not os.path.exists(n):
        with open(n + '.part', 'w') as o: subprocess.run([E + '/hop4c', 't=4.4', 'box=7', 'ctr=1', 'last=.2', 'nogo=1', 'm1=' + a, 'm2=' + b, 'f1=' + halo(f, a, 4), 'f2=' + halo(f, b, 4), A0[f]], stdout=o, env={**os.environ, 'VECLIB_MAXIMUM_THREADS': '1'})
        os.rename(n + '.part', n)
if __name__ == '__main__':
    with ThreadPool(int(sys.argv[1])) as p: p.map(go, J, chunksize=1)
    O = []
    for j in J:
        r = read(name(j)); O.append('%-9s share %s history 4, nobody may go over: 1, 2, 3 billion years after the crash %+.3f %+.3f %+.3f; at 15, 20, 27, 40 kpc %s; losing mark %.3f; books %.3f: %s' % (*j, r['e1'], r['e2'], r['e3'], ' '.join('%+.3f' % q for q in r['four']), r['les'], r['books'], 'off, as it must be' if abs(r['e2']) > .1 else 'NOT REFUSED'))
    O.append('HOP4 addendum B, sabotage; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled'); print('\n'.join(O)); open(H + '/hop4c_nogo.out', 'w').write('\n'.join(O) + '\n')

"""STO1B galaxies, from GWP14B's file. python3 galrun.py TAG PROCS MASSES HISTORIES|all [extra args]; writes _external_data/sto1b/gal_TAG.txt"""
import subprocess, sys, os
from multiprocessing.pool import ThreadPool
E = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '_external_data', 'sto1b')
SET = {'canonical': 'a0=9.3603e-11 k=500 q=.15 wb=900', 'alt': 'a0=1.1312e-10 k=500 q=.15 wb=900'}
NS = {'1e9': 6000, '1e10': 6000, '1e11': 12000, '3e11': 16000}
H = ['rat=%d aa=%g tg=%g tau=%g' % (q, a, g, t) for q in (20, 60) for a in (.5, 1) for g, t in ((1.5, .3), (3, 1.5), (6, 2.5))]
def run(j):
    f, m, i = j; o = subprocess.run(['nice', '-n', '10', os.path.join(E, 'gal'), 'mb=' + m, 'n=%d' % NS[m]] + SET[f].split() + H[i].split() + ex, capture_output=True, text=True).stdout.strip()
    return '|'.join([tag, f, m, str(i), o or 'STOP'])
if __name__ == '__main__':
    tag, procs, ms, hs, ex = sys.argv[1], int(sys.argv[2]), sys.argv[3].split(','), [int(i) for i in sys.argv[4].split(',')] if sys.argv[4] != 'all' else range(12), sys.argv[5:]
    with ThreadPool(procs) as p, open(os.path.join(E, f'gal_{tag}.txt'), 'w') as g:
        for s in p.imap(run, [(f, m, i) for m in ms for f in SET for i in hs]): g.write(s + '\n'); g.flush()

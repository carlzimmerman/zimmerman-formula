"""KNP1B: runs. python3 galrun.py TAG PROCS MASSES HISTORIES [switches p=, rate=, both0=, seed=]; writes _external_data/knp1b/gal_TAG.txt. Histories, shells and settings are GWP14B's.
FOOT in the environment limits the footings"""
import subprocess, sys, os
from multiprocessing.pool import ThreadPool
HERE = os.path.dirname(os.path.abspath(__file__)); E = os.path.join(HERE, '..', '..', '_external_data', 'knp1b')
SET = {'canonical': 'a0=9.3603e-11 k=500 q=.15 wb=900', 'alt': 'a0=1.1312e-10 k=500 q=.15 wb=900'}
NS = {'1e9': 6000, '1e10': 6000, '1e11': 12000, '3e11': 16000}
H = ['rat=%d aa=%g tg=%g tau=%g' % (q, a, g, t) for q in (20, 60) for a in (.5, 1) for g, t in ((1.5, .3), (3, 1.5), (6, 2.5))]
FT = os.environ.get('FOOT', 'canonical,alt').split(',')
def one(f, m, i, ex): return subprocess.run(['nice', '-n', '5', os.path.join(E, 'gal'), 'mb=' + m, 'n=%d' % NS[m]] + SET[f].split() + H[i].split() + ex, capture_output=True, text=True).stdout.strip()
if __name__ == '__main__':
    tag, procs, ms, hs, ex = sys.argv[1], int(sys.argv[2]), sys.argv[3].split(','), [int(i) for i in sys.argv[4].split(',')], sys.argv[5:]
    with ThreadPool(procs) as p, open(os.path.join(E, f'gal_{tag}.txt'), 'w') as g:
        for j, o in p.imap(lambda j: (j, one(*j, ex)), [(f, m, i) for m in ms for f in FT for i in hs]): g.write('|'.join([tag, j[0], j[1], str(j[2]), o or 'STOP']) + '\n'); g.flush()

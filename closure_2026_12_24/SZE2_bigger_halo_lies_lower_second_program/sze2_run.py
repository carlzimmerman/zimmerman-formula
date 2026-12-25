"""SZE2's falls. python3 -u -B sze2_run.py SET[,SET..] PROCS [again] -> _external_data/sze2/SET/*.txt, leaves out what is finished; a fall whose books stray by more than 3 per cent or whose middle ends in coarse cells is run again at once (D11).
Halos are HOP4's, read only. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, re, subprocess, sys, time
from multiprocessing.pool import ThreadPool
from sze2_build import halo, E
A0 = {'canonical': 'a0=9.3603e-11', 'alt': 'a0=1.1312e-10'}; LAW = ['size=1', 'alpha=3']; G = ['orb=0']
PAIR = {('1e10', 'equal'): ('5e9', '5e9'), ('1e10', 'three'): ('2.5e9', '7.5e9'), ('1e11', 'equal'): ('5e10', '5e10'), ('1e11', 'three'): ('2.5e10', '7.5e10'), ('3e11', 'equal'): ('1.5e11', '1.5e11'), ('3e11', 'three'): ('7.5e10', '2.25e11')}
def grid(m, rs=('equal', 'three')): return [(f, m, r, h) for r in rs for h in (4, 10) for f in A0]
Q = grid('1e11', ('equal',))
# set: falls, switches, the step is divided by this
SETS = {'known': ([('canonical', '1e11', 'equal', 4)], G, 1), 'zero': ([(f, '1e11', 'equal', 4) for f in A0], ['size=1', 'alpha=0'] + G, 1), 'control3': (grid('3e11'), G + ['one=1'], 2)}
for m in ('1e11', '3e11', '1e10'): SETS['gentle_' + m] = (grid(m), LAW + G, 2 if m == '3e11' else 1); SETS['fast_' + m] = (grid(m), LAW, 2 if m == '3e11' else 1)
for n, x in (('alpha1.5', ['alpha=1.5']), ('alpha6', ['alpha=6']), ('stream', ['read=2']), ('seed', ['seed=2'])): SETS['row_%s_gentle' % n] = (Q, LAW + G + x, 1); SETS['row_%s_fast' % n] = (Q, LAW + x, 1)
SETS['real_3e11'] = (grid('3e11', ('equal',)), LAW + ['orb=.7'], 2)
# D11: a fall whose books stray, or whose middle ends more than 50 cells from the middle of the box, is run again with the larger box and the fine cells that follow the two bodies; if its books still stray, with half and then a quarter of the step
TIER = ('', '_follow', '_follow_half', '_follow_quarter'); PART = (1, 1, 2, 4)
def path(s, j, k=0): return '%s/%s%s/%s_%s_%s_%d.txt' % (E, s, TIER[k], *j)
def read(p):
    if not os.path.exists(p): return None
    t = open(p).read(); l = [q for q in t.split('\n') if q.startswith('RUN')]
    if not l or 'CLAUSE' not in t: return None
    d = dict(re.findall(r'(\S+?)=(\S+)', l[0])); d['line'] = l[0]; g = re.search(r'SIZE alpha=\S+ held=(\d+) back=(\d+)', t); d['held'], d['back'] = g.groups(); g = re.search(r'PIECES (\d+) heatpays=(\S+) rest=(\S+) of binding (\S+)', t); d['pieces'] = g[1]; d['putback'] = re.search(r'putback=(\d+)', t)[1]; d['pays'] = float(g[2]) / float(g[4]) if d['joins'] != '0' else 0.; d['short'] = float(d['overdrawn']) / float(g[4]); return d
def good(d, k=0): return abs(float(d['stray'])) <= .03 and d['pays'] <= .01 and (k > 0 or abs(float(d['zs'])) <= 50 * float(d['h']))   # books within 3 per cent, and (D6, D9) heat paid less than 1 per cent of the binding, OWH8's line
def busy(p): return os.path.exists(p) and bool(subprocess.run(['/usr/sbin/lsof', '-t', p], capture_output=True).stdout)   # a fall that is still being written
def words(s, j, k):
    f, m, r, h = j; a, b = PAIR[m, r]; M = float(m) / 1e11; part = SETS[s][2] * PART[k]
    return ['t=%.3f' % (15 * M ** .25)] + (['box=14', 'foll=1', 'book=1'] if k else ['box=7']) + ['ctr=1', 'last=.2', 'm1=' + a, 'm2=' + b, 'f1=' + halo(f, a, h), 'f2=' + halo(f, b, h), A0[f]] + SETS[s][1] + (['dt=%.7f' % (.0015 * M ** .25 / part)] if part > 1 else []) + (['capj=%g' % (4e-3 / PART[k] ** 2)] if PART[k] > 1 else []) + (['tr=.5'] if s != 'known' else [])
def fall(s, j, k, out):   # D12: the places of all bits at the end are kept beside it
    q = path(s, j, k)[:-4] + '.places'; os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, 'w') as o: subprocess.run(['nice', '-n', '8', E + '/sze2'] + words(s, j, k) + ['prof=' + q], stdout=o, env={**os.environ, 'VECLIB_MAXIMUM_THREADS': '1'})
    if os.path.exists(q): subprocess.run(['gzip', '-f', q])
def one(s, j, k):
    p = path(s, j, k)
    while busy(p): time.sleep(20)
    if not read(p): fall(s, j, k, p)
def again(x):   # D12: a fall that counts but ended before places were kept is run once more with the same words; every printed digit must come back
    s, j = x; K = [k for k in range(4) if read(path(s, j, k))]
    if not K: return
    p = path(s, j, K[-1]); q = p[:-4] + '.again'
    if os.path.exists(p[:-4] + '.places.gz'): return
    fall(s, j, K[-1], q); print('again', s + TIER[K[-1]], *j, 'the same digits' if read(q) and read(q)['line'] == read(p)['line'] else 'NOT THE SAME', flush=True)
def go(x):
    s, j = x
    for k in range(4):
        one(s, j, k); d = read(path(s, j, k))
        if not d or good(d, k): break
    print('done', s, *j, 'step/%d%s' % (SETS[s][2] * PART[k], ' follow' if k else ''), ' '.join('%s=%s' % (q, d[q]) for q in ('OK', 'worst', 'at', 'lesser', 'free', 'stray', 'pays', 'short', 'pieces', 'joins', 'putback', 'rested', 'held', 'broken')) if d else 'NO RUN', flush=True)
if __name__ == '__main__':
    J = [(s, j) for s in sys.argv[1].split(',') for j in SETS[s][0]]
    with ThreadPool(int(sys.argv[2])) as p: p.map(again if len(sys.argv) > 3 and sys.argv[3] == 'again' else go, J, chunksize=1)

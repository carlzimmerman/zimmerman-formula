"""CLB1's falls. python3 -u -B clb1_run.py SET[,SET..] PROCS -> _external_data/clb1/SET/*.txt, leaves out what is finished. Halos are HOP4's, read only.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, re, subprocess, sys
from multiprocessing.pool import ThreadPool
from clb1_build import halo, E
A0 = {'canonical': 'a0=9.3603e-11', 'alt': 'a0=1.1312e-10'}; S6 = 'brest=.16666667'
PAIR = {('1e10', 'equal'): ('5e9', '5e9'), ('1e10', 'three'): ('2.5e9', '7.5e9'), ('1e11', 'equal'): ('5e10', '5e10'), ('1e11', 'three'): ('2.5e10', '7.5e10'), ('3e11', 'equal'): ('1.5e11', '1.5e11'), ('3e11', 'three'): ('7.5e10', '2.25e11')}
def grid(ms): return [(f, m, r, h) for m in ms for r in ('equal', 'three') for h in (4, 10) for f in A0]
LIGHT = [j for j in grid(['1e11']) if not (j[0] == 'canonical' and j[2] == 'three')]   # the others, and all at 1e10, have no meeting at w_b in HOP4's stored vote
# set: falls, switches, the step is divided by this
SETS = {'known': ([('canonical', '1e10', 'equal', 10), ('alt', '1e10', 'three', 4), ('canonical', '3e11', 'equal', 4)], [], 1),
        'nogo': ([(f, '3e11', 'equal', 4) for f in A0], [S6, 'nogo=1'], 1),
        'heavy': (grid(['3e11']), [S6], 4), 'light': (LIGHT, [S6], 1),
        'ceiling': (grid(['3e11']), ['wb=1e7'], 1),
        'own': (grid(['3e11']), ['bx=0'], 4), 'own_light': (LIGHT, ['bx=0'], 1),   # addendum A
        'row_half': (grid(['3e11']), ['brest=.5'], 4), 'own_seed': (grid(['3e11']), ['bx=0', 'seed=2'], 4), 'row_seed': (grid(['3e11']), [S6, 'seed=2'], 4)}
def args(s, j, part=None, T=None):
    f, m, r, h = j; a, b = PAIR[m, r]; M = float(m) / 1e11; part = part or SETS[s][2]; T = T or 15 * M ** .25
    return ['t=%.3f' % T, 'box=7', 'ctr=1', 'last=.2', 'm1=' + a, 'm2=' + b, 'f1=' + halo(f, a, h), 'f2=' + halo(f, b, h), A0[f]] + SETS[s][1] + (['dt=%.7f' % (.0015 * M ** .25 / part)] if part > 1 else []) + (['tr=.25'] if s != 'known' else [])
def go(x):
    s, j = x; n = '%s/%s/%s_%s_%s_%d.txt' % (E, s, *j); os.makedirs(os.path.dirname(n), exist_ok=True)
    if os.path.exists(n) and 'CLAUSE' in open(n).read(): return
    with open(n, 'w') as o: subprocess.run(['nice', '-n', '4', E + '/clb1'] + args(s, j), stdout=o, env={**os.environ, 'VECLIB_MAXIMUM_THREADS': '1'})
    print('done', s, *j, flush=True)
def read(p):
    t = open(p).read(); l = [q for q in t.split('\n') if q.startswith('RUN')]; c = re.search(r'CLAUSE spared=(\d+)', t)
    return ({**dict(re.findall(r'(\S+?)=(\S+)', l[0])), 'spared': c[1] if c else '?'}, l[0]) if l else (None, '')
if __name__ == '__main__':
    J = [(s, j) for s in sys.argv[1].split(',') for j in SETS[s][0]]
    with ThreadPool(int(sys.argv[2])) as p: p.map(go, J, chunksize=1)

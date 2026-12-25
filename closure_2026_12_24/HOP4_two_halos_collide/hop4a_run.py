"""HOP4 addendum A's collisions. python3 -u hop4a_run.py SET[,SET..] PROCS -> _external_data/hop4/runa_SET.txt, leaves out what is there. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, subprocess, sys
from multiprocessing.pool import ThreadPool
from hop4_build import halo, E
A0 = {'canonical': 'a0=9.3603e-11', 'alt': 'a0=1.1312e-10'}
PAIR = {('1e10', 'equal'): ('5e9', '5e9'), ('1e10', 'three'): ('2.5e9', '7.5e9'), ('1e11', 'equal'): ('5e10', '5e10'), ('1e11', 'three'): ('2.5e10', '7.5e10'), ('3e11', 'equal'): ('1.5e11', '1.5e11'), ('3e11', 'three'): ('7.5e10', '2.25e11')}
V = [(f, m, r, h) for m in ('1e11', '1e10', '3e11') for r in ('equal', 'three') for h in (4, 10) for f in A0]; W = [j for j in V if j[1] == '1e11']; B = [(f, '1e11', 'equal', h) for f in A0 for h in (1, 7)]
SETS = {'vote': (V, []), 'control': (V, ['one=1']), 'nogo': (W[:4], ['nogo=1']), 'a_stream': (W, ['read=2']), 'b_whole': (W, ['read=3']), 'c_twelfth': (W, ['rest=.0833333']), 'c_third': (W, ['rest=.3333333']), 'd_rest': (W, ['orb=0']), 'd_1000': (W, ['orb=.88']), 'd_500': (W, ['orb=.75']), 'd_rest_control': (W, ['orb=0', 'one=1']), 'f_seed_control': (W[:1], ['seed=2', 'one=1']), 'e_fine': (W[:4], ['h=FINE']), 'f_seed': (W, ['seed=2']), 'g_twice': (W[:4], ['nc=160000', 'ns=40000']), 'cold': (W, ['cold=1']), 'alone': (W, ['alone=1']), 'more': (B, []), 'more_control': (B, ['one=1'])}
RL = {('canonical', '1e11'): 155.2, ('alt', '1e11'): 140.9}
def run(j):
    s, (f, m, r, h) = j; a, b = PAIR[m, r]; x = [('h=%.4f' % (RL[f, m] / 208)) if e == 'h=FINE' else e for e in SETS[s][1]] + (['dt=.00075'] if s == 'e_fine' else [])
    o = subprocess.run(['nice', '-n', '2', E + '/hop4a', 't=%.3f' % (15 * (float(m) / 1e11) ** .25), 'box=7', 'ctr=1', 'last=.2', 'm1=' + a, 'm2=' + b, 'f1=' + halo(f, a, h), 'f2=' + halo(f, b, h), A0[f]] + x, capture_output=True, text=True, env={**os.environ, 'VECLIB_MAXIMUM_THREADS': '1'}); return s, '|'.join([f, m, r, str(h), o.stdout.strip().split('\n')[-1] or 'STOP %d' % o.returncode])
if __name__ == '__main__':
    J = []
    for s in sys.argv[1].split(','):
        fn = E + '/runa_%s.txt' % s; have = {tuple(l.split('|')[:4]) for l in open(fn)} if os.path.exists(fn) else set(); J += [(s, j) for j in SETS[s][0] if (*j[:3], str(j[3])) not in have]
    J.sort(key=lambda x: ('1e11', '1e10', '3e11').index(x[1][1]))
    with ThreadPool(int(sys.argv[2])) as p:
        for s, l in p.imap_unordered(run, J): open(E + '/runa_%s.txt' % s, 'a').write(l + '\n')

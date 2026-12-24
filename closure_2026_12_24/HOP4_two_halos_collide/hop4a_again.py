"""HOP4 addendum A, D18 and D19: falls whose books stray by more than 3 per cent, again with smaller steps. python3 -u hop4a_again.py PROCS -> _external_data/hop4/again_*.txt. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, re, subprocess, sys, time
from multiprocessing.pool import ThreadPool
from hop4a_run import PAIR, A0, halo, E
def go(j):
    f, m, r, h, part = j; h = int(h); a, b = PAIR[m, r]; M = float(m) / 1e11; n = '%s/again_%s_%s_%s_%s_%s.txt' % (E, f, m, r, h, 'half' if part == 2 else 'quarter')
    if os.path.exists(n) and 'RUN' in open(n).read(): return
    T = 15 * M ** .25 if part == 2 else 3.
    with open(n, 'w') as o: subprocess.run(['nice', '-n', '1', E + '/hop4a', 't=%.3f' % T, 'dt=%.7f' % (.0015 * M ** .25 / part), 'box=7', 'ctr=1', 'last=.2', 'tr=.25', 'm1=' + a, 'm2=' + b, 'f1=' + halo(f, a, h), 'f2=' + halo(f, b, h), A0[f]], stdout=o, env={**os.environ, 'VECLIB_MAXIMUM_THREADS': '1'})
def due():
    J = []
    for l in open(E + '/runa_vote.txt') if os.path.exists(E + '/runa_vote.txt') else []:
        f, m, r, h, o = l.rstrip('\n').split('|', 4); d = dict(re.findall(r'(\S+?)=(\S+)', o))
        if abs(float(d.get('stray', 1))) > .03: J.append((f, m, r, h, 4 if float(d.get('free', 1)) > .05 else 2))
    return J
if __name__ == '__main__':
    done = set()
    with ThreadPool(int(sys.argv[1])) as p:
        while True:
            for j in due():
                if j not in done: done.add(j); p.apply_async(go, (j,), error_callback=lambda e: print('ERROR', repr(e), flush=True))
            if sum(1 for _ in open(E + '/runa_vote.txt')) >= 24: break
            time.sleep(10)
        p.close(); p.join()

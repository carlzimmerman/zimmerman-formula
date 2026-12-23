"""HEQ5B side F runs. run_f.py SET PROCS ; appends runs_f_SET.txt"""
import os, subprocess, itertools, sys
from multiprocessing.pool import ThreadPool
B = '../../_external_data/heq5b/heq5b'
A0 = {'can': '9.3603e-11', 'alt': '1.1312e-10'}
H = ['rat=%d aa=%g tg=%g tau=%g' % (q, a, g, t) for q in (20, 60) for a in (.5, 1) for g, t in ((1.5, .3), (3, 1.5), (6, 2.5))]
jobs = []
def add(tag, mbs, tls, extra=''):
    for tl, m, f, h in itertools.product(tls, mbs, A0, H): jobs.append((tag, f, m, tl, h, extra))
S = sys.argv[1]
if S == 'vote':
    add('vote', ['1e10'], ['0.5', '1', '2', '4', '8', '16', '0.25', '1e30']); add('vote', ['1e9', '1e11'], ['0.5', '1', '2', '4'])
if S == 'extra':
    T = sys.argv[3].split(',')
    add('j0.2', ['1e10'], T, 'j=0.2'); add('RISING', ['1e10'], T, 'lim=1'); add('N8000', ['1e10'], T, 'n=8000'); add('mean', ['1e10'], T, 'vm=0')
    add('radial', ['1e10'], T, 'lt=0'); add('fromturn', ['1e10'], T, 'lt=2')
if S == 'big': add('big', ['1e9', '1e11'], sys.argv[3].split(','))
if S == 'j02': add('j0.2', ['1e9', '1e10', '1e11'], ['1', '2'], 'j=0.2'); add('j0.5', ['1e10'], ['2', '4'], 'j=0.5'); add('radial', ['1e10'], ['1', '2'], 'lt=0')
def run(j):
    t, f, m, tl, h, x = j
    o = subprocess.run(['nice', '-n', '5', B, 'a0=' + A0[f], 'mb=' + m, 'tl=' + tl] + h.split() + x.split(), capture_output=True, text=True).stdout.strip()
    return '|'.join([t, f, m, tl, h, o or 'STOP'])
os.environ['OMP_NUM_THREADS'] = '1'
with ThreadPool(int(sys.argv[2])) as p, open('runs_f_%s.txt' % S, 'w') as g:
    for s in p.imap(run, jobs): g.write(s + '\n'); g.flush()

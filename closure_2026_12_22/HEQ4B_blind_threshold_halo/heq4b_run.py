"""HEQ4B runs. Usage: heq4b_run.py. Writes heq4b_runs.txt and heq4b_words.out."""
import os, subprocess, itertools, re
from multiprocessing.pool import ThreadPool
B = '../../_external_data/heq4b/heq4b'
A0 = {'can': '9.3603e-11', 'alt': '1.1312e-10'}
MB = ['1e9', '1e10', '1e11']; LIM = {'RISING': 1, 'HUBBLE': 2, 'FIXED': 0, 'ZERO': 3}
GA = [(1.5, .3), (3, 1.5), (6, 2.5)]
A1 = ['rat=%d aa=%g tg=%g tau=%g' % (q, a, g, t) for q in (20, 60) for a in (.5, 1) for g, t in GA]
H1 = ['ic=1 x=%g od=%d tg=%g tau=%g' % (x, o, g, t) for x, o in ((1, 0), (1, 1), (3, 1)) for g in (1.5, 6) for t in (.3, 2.5)]
jobs = []
def add(tag, fps, mbs, lims, hist, extra):
    for f, m, l, h in itertools.product(fps, mbs, lims, hist):
        jobs.append((tag, f, m, l, h, extra))
F = ['can', 'alt']; L2 = ['RISING', 'HUBBLE']
add('S', F, MB, L2, A1, 'n=400')
add('S_fine', F, ['1e10'], L2, A1, 'n=800 dtf=0.5')
add('S_sl.001', F, ['1e10'], ['HUBBLE'], A1, 'n=400 sl=0.001')
add('S_sl.01', F, ['1e10'], ['HUBBLE'], A1, 'n=400 sl=0.01')
add('S_zero', F, MB, ['ZERO'], A1, 'n=400')
add('S_fixed', F, MB, ['FIXED'], A1, 'n=400')
add('S_y0.10', F, MB, L2, A1, 'n=400 y0=0.10')
add('H_F', F, MB, L2, H1, 'n=400 ord=0')
add('H_O', F, MB, L2, H1, 'n=400 ord=1')
add('M', F, MB, L2, A1, 'kind=1 n=8000')
add('M_16k', F, ['1e10'], L2, A1, 'kind=1 n=16000')
add('M_4k', F, ['1e10'], L2, A1, 'kind=1 n=4000')
def run(j):
    tag, f, m, l, h, x = j
    c = ['nice', '-n', '5', B, 'a0=' + A0[f], 'mb=' + m, 'lim=%d' % LIM[l]] + h.split() + x.split()
    try: o = subprocess.run(c, capture_output=True, text=True, timeout=900).stdout.strip()
    except subprocess.TimeoutExpired: o = 'STOP'
    return '|'.join([tag, f, m, l, h, o or 'STOP'])
os.environ['OMP_NUM_THREADS'] = '1'
with ThreadPool(4) as p, open('heq4b_runs.txt', 'w') as g:
    for s in p.imap(run, jobs, chunksize=1): g.write(s + '\n'); g.flush()

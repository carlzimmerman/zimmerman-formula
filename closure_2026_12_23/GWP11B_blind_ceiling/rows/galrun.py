"""GWP11B galaxies. python3 galrun.py TAG PROCS SC TAUS MASSES [extra args]; appends _external_data/gwp11b/gal_TAG.txt"""
from model import SET
import subprocess, itertools, sys, os
from multiprocessing.pool import ThreadPool
E = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '_external_data', 'gwp11b')
A0 = {'canonical': '9.3603e-11', 'alt': '1.1312e-10'}
H = ['rat=%d aa=%g tg=%g tau=%g' % (q, a, g, t) for q in (20, 60) for a in (.5, 1) for g, t in ((1.5, .3), (3, 1.5), (6, 2.5))]
tag, procs, sc, taus, ms = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4].split(','), sys.argv[5].split(','); ex = sys.argv[6:]
jobs = [(tag, f, m, sc, t, h) for m in ms for t in taus for f in A0 for h in H if f in os.environ.get('FOOTS', 'canonical,alt')]
def run(j):
    _, f, m, s, t, h = j; n = [] if any(x.startswith('n=') for x in ex) else ['n=4000' if m in ('1e11', '3e11') else 'n=2500']
    o = subprocess.run(['nice', '-n', '5', os.path.join(E, 'gal_rows'), 'a0=' + A0[f], 'mb=' + m, 'tl=' + t, 'sc=' + (s if s not in SET else '%.12g' % (SET[s](f))), 'fall=%d' % (s in SET)] + n + h.split() + ex, capture_output=True, text=True).stdout.strip()
    return '|'.join(list(j) + [o or 'STOP'])
with ThreadPool(procs) as p, open(os.path.join(E, f'gal_{tag}.txt'), 'a') as g:
    for s in p.imap(run, jobs): g.write(s + '\n'); g.flush()

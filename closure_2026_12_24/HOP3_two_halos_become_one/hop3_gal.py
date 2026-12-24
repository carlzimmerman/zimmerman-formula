"""HOP3, galaxies (FROZEN_CRITERIA.md section 3); HOP2's driver. python3 hop3_gal.py TAG PROCS MASSES HISTORIES|all FOOTINGS|both [extra args]; appends _external_data/hop3/gal_TAG.txt, leaves out what is there; a run is stopped after LIMIT seconds of computing time (DEPARTURES D2).
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import subprocess, sys, os, resource
from multiprocessing.pool import ThreadPool
E = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '_external_data', 'hop3'); LIMIT = 900
SET = {'canonical': 'a0=9.3603e-11 k=500 q=.15 wb=900', 'alt': 'a0=1.1312e-10 k=500 q=.15 wb=900'}
NS = {'1e9': 6000, '1e10': 6000, '1e11': 6000, '3e11': 8000}
H = ['rat=%d aa=%g tg=%g tau=%g' % (q, a, g, t) for q in (20, 34, 60) for a in (.5, 1) for g, t in ((1.5, .3), (3, 1.5), (6, 2.5))]   # 0 to 5: X 20; 6 to 11: X 34; 12 to 17: X 60, beside
def run(j):
    f, m, i = j; n = [] if any(x.startswith('n=') for x in ex) else ['n=%d' % NS[m]]
    try: o = subprocess.run(['nice', '-n', '8', os.path.join(E, 'gal_own' if any(x.startswith('own=') for x in ex) else 'gal_kick' if any(x.startswith('kick=') for x in ex) else 'gal_help' if any(x.startswith('help=') for x in ex) else 'gal'), 'mb=' + m] + n + SET[f].split() + H[i].split() + ex, capture_output=True, text=True, preexec_fn=lambda: resource.setrlimit(resource.RLIMIT_CPU, (LIMIT, LIMIT))).stdout.strip()
    except subprocess.TimeoutExpired: o = 'STOP'
    return '|'.join([tag, f, m, str(i), o or 'STOP'])
if __name__ == '__main__':
    tag, procs, ms, hs, fs, ex = sys.argv[1], int(sys.argv[2]), sys.argv[3].split(','), [int(i) for i in sys.argv[4].split(',')] if sys.argv[4] != 'all' else range(12), list(SET) if sys.argv[5] == 'both' else [sys.argv[5]], sys.argv[6:]
    fn = os.path.join(E, f'gal_{tag}.txt'); have = {tuple(s.split('|')[1:4]) for s in open(fn)} if os.path.exists(fn) else set()
    J = [(f, m, i) for i in hs for m in ms for f in fs if (f, m, str(i)) not in have]
    with ThreadPool(procs) as p, open(fn, 'a') as g:
        for s in p.imap_unordered(run, J): g.write(s + '\n'); g.flush()

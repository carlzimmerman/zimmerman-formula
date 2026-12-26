"""GRH4 runs. python3 -B grh4_run.py PROCS vote|rows ; one file per run in _external_data/grh4/runs. Information only; adopts nothing; footings never pooled."""
import os, sys, subprocess, time; from multiprocessing.pool import ThreadPool
HERE = os.path.dirname(os.path.abspath(__file__)); EXT = os.path.join(HERE, '..', '..', '_external_data', 'grh4'); RUNS = EXT + '/runs'; os.makedirs(RUNS, exist_ok=True)
A0 = dict(canonical='9.3603e-11', alt='1.1312e-10'); NS = {'1e9': 6000, '1e10': 6000, '1e11': 12000, '3e11': 16000}; H = ['rat=%d aa=%g tg=%g tau=%g' % (q, a, g, t) for q in (20, 60) for a in (.5, 1) for g, t in ((1.5, .3), (3, 1.5), (6, 2.5))]
ROW = dict(main='', control='mark=0', nobody='cross=0 six=0', early='', seed='seed=2', fine='', Bhalf='b=.0376', Btwice='b=.1504', wb800='wb=800', wb1000='wb=1000', no6='six=0')
def path(j): return RUNS + '/' + '_'.join(map(str, j)) + '.txt'
def one(j):
    p = path(j); t0 = time.time(); f, m, i, tm, sh, r = j
    if not os.path.exists(p):
        o = subprocess.run(['nice', '-n', '10', EXT + '/gal', 'mb=' + m, 'n=%d' % (NS[m] * (2 if r == 'fine' else 1)), 'a0=' + A0[f], 'kin=1', 'k=500', 'q=.15', 'wb=900', 'tm=%s' % tm, 'sh=%s' % sh] + H[i].split() + ROW[r].split(), capture_output=True, text=True).stdout
        if 'RUN' in o: open(p + '.t', 'w').write(o); os.replace(p + '.t', p)
    return j, time.time() - t0
V = [(m, i, tm, sh) for m in NS for tm in (3.3, 5.9) for i in (0, 3, 6, 9) for sh in (.5, .15)]
def rowjobs(r, f): return [(f, m, i, tm, sh, r) for m in ('1e11', '3e11') for i in (3, 9) for tm in ((2.15,) if r == 'early' else (3.3, 5.9)) for sh in (.5, .15)] + ([(f, m, i, 2.15, sh, r) for m in ('1e11', '3e11') for i in (0, 6) for sh in (.5, .15)] if r == 'early' else [])
def jobs(w):
    if w == 'vote': return [(f, *v, 'main') for v in V for f in A0] + [(f, *v, 'control') for v in V for f in A0] + [(f, *v, 'nobody') for v in V if v[0] in ('1e10', '1e11') and v[3] == .5 for f in A0]
    return [j for r in ('early', 'seed', 'Bhalf', 'Btwice', 'wb800', 'wb1000', 'no6', 'fine') for f in A0 for j in rowjobs(r, f)]
if __name__ == '__main__':
    J = [j for w in sys.argv[2:] for j in jobs(w) if not os.path.exists(path(j))]; t = time.time(); print(len(J), 'runs', flush=True)
    with ThreadPool(int(sys.argv[1])) as p:
        for n, (j, s) in enumerate(p.imap_unordered(one, J, 1)): print('%d of %d, %.0f s: %s %.0f s' % (n + 1, len(J), time.time() - t, ' '.join(map(str, j)), s), flush=True)
    print('done', flush=True)

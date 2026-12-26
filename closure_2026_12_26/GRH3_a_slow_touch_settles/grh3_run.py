"""GRH3 runs. python3 -B grh3_run.py PROCS vote|rows|beside|row:NAME ; one small file per run in _external_data/grh3/runs. Information only; adopts nothing; footings never pooled."""
import os, sys, subprocess, time; from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); OLD = os.path.join(HERE, '..', '..', 'closure_2026_12_23', 'GWP14B_blind_drag_and_breaking'); EXT = os.path.join(HERE, '..', '..', '_external_data', 'grh3'); RUNS = EXT + '/runs'; os.makedirs(RUNS, exist_ok=True); sys.path.insert(0, OLD)
A0 = dict(canonical='9.3603e-11', alt='1.1312e-10'); NS = {'1e7': 6000, '1e8': 6000, '1e9': 6000, '1e10': 6000, '6.6e10': 12000, '1e11': 12000, '3e11': 16000}; H = ['rat=%d aa=%g tg=%g tau=%g' % (q, a, g, t) for q in (20, 60) for a in (.5, 1) for g, t in ((1.5, .3), (3, 1.5), (6, 2.5))]
#            galaxy program                                 cluster program, (b, bsc, conv, rest)
STD = (.0752, 0, 1, 1)
ROW = dict(main=('', {}, STD), seed=('seed=2', dict(seed=2), STD), fine=('ad=.025 cap=2e-4 tf=5e-4 wid=.025', {}, STD), wb800=('wb=800', dict(wb=800.), STD), wb1000=('wb=1000', dict(wb=1000.), STD),
           K333=('k=333.333 q=.225', dict(k=1000 / 3, q=.225), STD), K750=('k=750 q=.1', dict(k=750., q=.1), STD), Bgoes=('bsc=1', {}, (.0752, 1, 1, 1)), Bhalf=('b=.0376', {}, (.0376, 0, 1, 1)), Btwice=('b=.1504', {}, (.1504, 0, 1, 1)),
           nowall=('b=0', {}, (0., 0, 1, 1)), ordinary=('free=1', dict(allfree=1), STD))
def path(j): return RUNS + '/' + '_'.join(str(x) for x in j) + ('.txt' if j[0] == 'g' else '.npz')
def one(j):
    p = path(j); t = time.time()
    if os.path.exists(p): return j, 0
    if j[0] == 'g':
        _, f, m, i, r = j; n = NS[m] * (2 if r == 'fine' else 1); o = subprocess.run(['nice', '-n', '10', EXT + '/gal', 'mb=' + m, 'n=%d' % n, 'a0=' + A0[f], 'kin=1', 'k=500', 'q=.15', 'wb=900'] + H[i].split() + ROW[r][0].split(), capture_output=True, text=True).stdout.strip()
        if o.startswith('RUN'): open(p + '.t', 'w').write(o + '\n'); os.replace(p + '.t', p)
    else:
        import ctypes as C, numpy as np, model as M; M.lib = C.CDLL(EXT + '/shell.so'); M.lib.grh_set.argtypes = [C.c_double] + [C.c_int] * 3; _, f, k, e, r = j; M.lib.grh_set(*ROW[r][2]); S = {**M.SETTING, **ROW[r][1], 'law': 3}
        if k in M.KIND: o = M.cluster(k, f, e, **S)
        else: import groups as GG; t_, Mt = GG.body(int(k[-1]))[:2]; o = M.cluster('XCOP', f, e, table=t_, Mt=Mt, Rb0=2000., R=GG.GRID, z=.02, **S)
        np.savez(p + '.t.npz', K=o[0], b=o[1], mb=o[2], eng=M.call.eng, f=M.call.f, led=M.call.led); os.replace(p + '.t.npz', p)
    return j, time.time() - t
MS = tuple(NS)[2:]; G = lambda r, ms=MS, hs=range(12): [('g', f, m, i, r) for m in ms for i in hs for f in A0]
CL = lambda r: [('c', f, k, e, r) for e in (.4, .25, .6) for k in ('XCOP', 'CLASH') for f in A0] + [('c', f, k, e, r) for e in (.4, .25) for k in ('group1', 'group2') for f in A0]
FEW = (3, 6, 9, 10); BIG = ('6.6e10', '1e11', '3e11'); ROWS = ('seed', 'fine', 'wb800', 'wb1000', 'K333', 'K750', 'Bgoes', 'Bhalf', 'Btwice')
def row(r): return G(r, BIG, FEW) + ([] if r == 'fine' else CL(r))
def jobs(w):
    if w.startswith('row:'): return row(w[4:])
    if w == 'vote': return CL('main') + G('main')
    if w == 'rows': return [a for r in ROWS for a in row(r)]
    return G('main', ('1e7', '1e8')) + row('nowall') + G('ordinary') + CL('ordinary')
if __name__ == '__main__':
    os.nice(10); J = [j for w in sys.argv[2:] for j in jobs(w) if not os.path.exists(path(j))]; t = time.time(); print(len(J), 'runs', flush=True)
    with Pool(int(sys.argv[1])) as p:
        for n, (j, s) in enumerate(p.imap_unordered(one, J, 1)): print('%d of %d, %.0f s: %s %.0f s' % (n + 1, len(J), time.time() - t, ' '.join(map(str, j)), s), flush=True)
    print('done', flush=True)

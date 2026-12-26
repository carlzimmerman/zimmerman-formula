"""GRH1 runs. python3 -B grh1_run.py PROCS vote|rows|beside|late|row:NAME ; one small file per run in _external_data/grh1/runs. Information only; adopts nothing; footings never pooled."""
import os, sys, subprocess, time; from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); OLD = os.path.join(HERE, '..', '..', 'closure_2026_12_23', 'GWP14B_blind_drag_and_breaking'); EXT = os.path.join(HERE, '..', '..', '_external_data', 'grh1'); RUNS = EXT + '/runs'; os.makedirs(RUNS, exist_ok=True); sys.path.insert(0, OLD)
A0 = dict(canonical='9.3603e-11', alt='1.1312e-10'); NS = {'1e9': 6000, '1e10': 6000, '1e11': 12000, '3e11': 16000}; H = ['rat=%d aa=%g tg=%g tau=%g' % (q, a, g, t) for q in (20, 60) for a in (.5, 1) for g, t in ((1.5, .3), (3, 1.5), (6, 2.5))]
#            galaxy program                                 cluster program, (b, bsc, conv, rest, born)
ROW = dict(main=('', {}, ()), seed=('seed=2', dict(seed=2), ()), fine=('ad=.025 cap=2e-4 tf=5e-4 wid=.025', dict(wid=.025, eta=.025, dtmax=.01), ()), wb800=('wb=800', dict(wb=800.), ()), wb1000=('wb=1000', dict(wb=1000.), ()),
           K333=('k=333.333 q=.225', dict(k=1000 / 3, q=.225), ()), K750=('k=750 q=.1', dict(k=750., q=.1), ()), Bgoes=('bsc=1', {}, (.0752, 1, 1, 1, 0)), nowall=('b=0', {}, (0., 0, 1, 1, 0)), anybreak=('rest=0', {}, (.0752, 0, 1, 0, 0)), stays=('conv=0', {}, (.0752, 0, 0, 1, 0)), ordinary=('free=1', dict(allfree=1), ()))
def path(j): return RUNS + '/' + '_'.join(str(x) for x in j) + ('.txt' if j[0] == 'g' else '.npz')
def one(j):
    p = path(j); t = time.time()
    if os.path.exists(p): return j, 0
    if j[0] == 'g':
        _, f, m, i, r = j; n = NS[m] * (2 if r == 'fine' else 1); o = subprocess.run(['nice', '-n', '10', EXT + '/gal', 'mb=' + m, 'n=%d' % n, 'a0=' + A0[f], 'kin=1', 'k=500', 'q=.15', 'wb=900'] + H[i].split() + ROW[r][0].split(), capture_output=True, text=True).stdout.strip()
        if o.startswith('RUN'): open(p + '.t', 'w').write(o + '\n'); os.replace(p + '.t', p)
    else:
        import ctypes as C, numpy as np, model as M; M.lib = C.CDLL(EXT + '/shell.so'); M.lib.grh_set.argtypes = [C.c_double] + [C.c_int] * 4; _, f, k, e, r = j; M.lib.grh_set(*(ROW[r][2] or (.0752, 0, 1, 1, 0))); S = {**M.SETTING, **ROW[r][1], 'law': 3}
        if k in M.KIND: o = M.cluster(k, f, e, **S)
        else: import groups as GG; t_, Mt = GG.body(int(k[-1]))[:2]; o = M.cluster('XCOP', f, e, table=t_, Mt=Mt, Rb0=2000., R=GG.GRID, z=.02, **S)
        np.savez(p + '.t.npz', K=o[0], b=o[1], mb=o[2], eng=M.call.eng, f=M.call.f, led=M.call.led); os.replace(p + '.t.npz', p)
    return j, time.time() - t
G = lambda r, ms=tuple(NS), hs=range(12): [('g', f, m, i, r) for m in ms for i in hs for f in A0]
CL = lambda r: [('c', f, k, e, r) for e in (.4, .25, .6) for k in ('XCOP', 'CLASH') for f in A0] + [('c', f, k, e, r) for e in (.4, .25) for k in ('group1', 'group2') for f in A0]
FEW = (3, 6, 9, 10); ROWS = ('seed', 'fine', 'wb800', 'wb1000', 'K333', 'K750', 'Bgoes')
def jobs(w):
    if w.startswith('row:'): return G(w[4:], ('1e11', '3e11'), FEW) + CL(w[4:])
    if w == 'late': return G('main', ('1e11', '3e11'), (9, 10, 11, 6, 7, 8))   # part of the vote, quick ones first (D3)
    if w == 'vote': return CL('main') + G('main')
    if w == 'rows': return [a for r in ROWS for a in G(r, ('1e11', '3e11'), FEW) + CL(r)]
    return G('ordinary') + G('stays', ('1e10', '1e11'), range(6, 12)) + [a for r in ('nowall', 'anybreak') for a in G(r, ('1e10', '1e11', '3e11'), FEW) + CL(r)] + CL('ordinary')
if __name__ == '__main__':
    os.nice(10); J = [j for w in sys.argv[2:] for j in jobs(w) if not os.path.exists(path(j))]; t = time.time(); print(len(J), 'runs', flush=True)
    with Pool(int(sys.argv[1])) as p:
        for n, (j, s) in enumerate(p.imap_unordered(one, J, 1)): print('%d of %d, %.0f s: %s %.0f s' % (n + 1, len(J), time.time() - t, ' '.join(map(str, j)), s), flush=True)
    print('done', flush=True)

"""GRH5 runs. python3 -B grh5_run.py PROCS vote|sabotage|rows ; one file per run in _external_data/grh5v/runs. Information only; adopts nothing; footings never pooled."""
import os, sys, subprocess, time; from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); OLD = os.path.join(HERE, '..', '..', 'closure_2026_12_23', 'GWP14B_blind_drag_and_breaking'); EXT = os.path.join(HERE, '..', '..', '_external_data', 'grh5v'); RUNS = EXT + '/runs'; os.makedirs(RUNS, exist_ok=True); sys.path.insert(0, OLD)
A0 = dict(canonical='9.3603e-11', alt='1.1312e-10'); NS = {'1e9': 6000, '1e10': 6000, '6.6e10': 12000, '1e11': 12000, '3e11': 16000}; H = ['rat=%d aa=%g tg=%g tau=%g' % (q, a, g, t) for q in (20, 60) for a in (.5, 1) for g, t in ((1.5, .3), (3, 1.5), (6, 2.5))]; MM = ('1e9', '1e10', '1e11', '3e11'); WB = 750.
#            galaxy program      cluster program: w_b, share, b, setting
ROW = dict(main=('', WB, .5, .0752, {}), control=('mark=0', WB, .5, .0752, {}), sab=('heal=0 chain=1', WB, .5, .0752, {}), seed=('seed=2', WB, .5, .0752, dict(seed=2)), fine=('', WB, .5, .0752, {}), wb700=('wb=700', 700., .5, .0752, {}), wb800=('wb=800', 800., .5, .0752, {}),
           heal4=('whs=.4', WB, .4, .0752, {}), heal6=('whs=.6', WB, .6, .0752, {}), Bhalf=('b=.0376', WB, .5, .0376, {}), Btwice=('b=.1504', WB, .5, .1504, {}), lowest=('touched=0', WB, .5, .0752, {}))
def path(j): return RUNS + '/' + '_'.join(str(x) for x in j) + ('.npz' if j[0] == 'c' else '.txt')
def one(j):
    p = path(j); t = time.time()
    if os.path.exists(p): return j, 0
    if j[0] != 'c':
        f, m, i, r = j[1], j[2], j[3], j[-1]; x = ['tm=%s' % j[4], 'sh=%s' % j[5]] if j[0] == 'm' else []; n = NS[m] * (2 if r == 'fine' else 1)
        o = subprocess.run(['nice', '-n', '8', EXT + '/gal', 'mb=' + m, 'n=%d' % n, 'a0=' + A0[f], 'kin=1', 'k=500', 'q=.15', 'wb=%g' % WB] + x + H[i].split() + ROW[r][0].split(), capture_output=True, text=True).stdout
        if 'RUN' in o: open(p + '.t', 'w').write(o); os.replace(p + '.t', p)
    else:
        import ctypes as C, numpy as np, model as M; _, f, k, e, r = j; _, wb, whs, b, s = ROW[r]; M.lib = C.CDLL(EXT + '/shell.so'); M.lib.grh_set.argtypes = [C.c_double] + [C.c_int] * 3; M.lib.grh_set(b, 0, 1, 1); M.lib.heal_set.argtypes = [C.c_int, C.c_int, C.c_double]; M.lib.heal_set(1, 0, whs); S = {**M.SETTING, **s, 'law': 3, 'wb': wb}
        if k in M.KIND: o = M.cluster(k, f, e, **S)
        else: import groups as GG; t_, Mt = GG.body(int(k[-1]))[:2]; o = M.cluster('XCOP', f, e, table=t_, Mt=Mt, Rb0=2000., R=GG.GRID, z=.02, **S)
        np.savez(p + '.t.npz', K=o[0], b=o[1], mb=o[2], eng=M.call.eng, f=M.call.f, led=M.call.led); os.replace(p + '.t.npz', p)
    return j, time.time() - t
V = [(m, i, tm, sh) for m in MM for tm in (3.3, 5.9) for i in (0, 3, 6, 9) for sh in (.5, .15)]
CL = lambda r: [('c', f, k, e, r) for e in (.4, .25, .6) for k in ('XCOP', 'CLASH') for f in A0] + [('c', f, k, e, r) for e in (.4, .25) for k in ('group1', 'group2') for f in A0]
GAL = [('g', f, m, i, 'main') for m in NS for i in range(12) for f in A0]; ROWS = tuple(ROW)[3:]
rowm = lambda r: [('m', f, m, i, tm, .5, r) for m in ('1e11', '3e11') for i in (3, 6, 9) for tm in (3.3, 5.9) for f in A0]
def row(r): return rowm(r) + ([] if r in ('fine', 'lowest') else CL(r))
SAB = [('m', f, '3e11', i, tm, .5, 'sab') for i in (6, 9) for tm in (3.3, 5.9) for f in A0]
def jobs(w):
    if w == 'vote': return CL('main') + [('m', f, *v, r) for r in ('main', 'control') for v in V[::-1] for f in A0] + GAL
    return SAB if w == 'sabotage' else [a for r in ROWS for a in row(r)]
if __name__ == '__main__':
    J = [j for w in sys.argv[2:] for j in jobs(w) if not os.path.exists(path(j))]; t = time.time(); print(len(J), 'runs', flush=True)
    with Pool(int(sys.argv[1])) as p:
        for n, (j, s) in enumerate(p.imap_unordered(one, J, 1)): print('%d of %d, %.0f s: %s %.0f s' % (n + 1, len(J), time.time() - t, ' '.join(map(str, j)), s), flush=True)
    print('done', flush=True)

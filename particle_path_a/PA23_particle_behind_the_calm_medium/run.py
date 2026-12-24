"""PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
PA23 runs. python3 run.py PROCS SET CAND[:key=val,...] ...   SET: screen, vote, groups, votegal, votecl. One small file per run in _external_data/pa23; done ones are skipped."""
import os, subprocess, sys, time
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.append(os.path.join(HERE, '..', '..', 'closure_2026_12_23', 'GWP14B_blind_drag_and_breaking'))
import numpy as np
from model import cluster, call, EXT, A0
BASE = dict(k=500., q=.15, wb=900., form=1, s=1., b2=5., cf=1., iso=1, soft=1, bl=1, fs=1, half=0)
CAND = dict(HARD=dict(s=0.), VDW=dict(s=2 / 3), POL=dict(s=1.), DIP=dict(s=4 / 3), YUK=dict(form=2), ATOM=dict(form=3, s=7., iso=0), COLD=None)
NS = {'1e9': 6000, '1e10': 6000, '1e11': 12000, '3e11': 16000}
H = ['rat=%d aa=%g tg=%g tau=%g' % (q, a, g, t) for q in (20, 60) for a in (.5, 1) for g, t in ((1.5, .3), (3, 1.5), (6, 2.5))]
def setting(tag):
    c, _, kv = tag.partition(':'); d = CAND[c]
    if d is None: return None
    d = {**BASE, **d}
    for x in filter(None, kv.split(',')): a, b = x.split('='); d[a] = type(BASE[a])(float(b))
    return d
def fgal(tag, f, m, i): return os.path.join(EXT, f'gal_{tag}_{f}_{m}_{i}.txt')
def fcl(tag, kind, f, e): return os.path.join(EXT, f'cl_{tag}_{kind}_{f}_{e}.npz')
def fgr(tag, st, f, e): return os.path.join(EXT, f'grp_{tag}_{st}_{f}_{e}.npz')
def one(j):
    t0 = time.time(); what, tag = j[:2]; d = setting(tag); hf = d.pop('half') if d else 0; res = dict(n=10000, no=2000) if hf else {}
    if what == 'gal':
        fn = fgal(tag, *j[2:]); f, m, i = j[2:]
        if os.path.exists(fn): return
        a = 'k=0 free=1' if d is None else 'law=3 ' + ' '.join(f'{k}={v}' for k, v in d.items())
        q = subprocess.run([os.path.join(EXT, 'gal5'), 'mb=' + m, 'n=%d' % (NS[m] // (2 if hf else 1)), 'a0=' + {'canonical': '9.3603e-11', 'alt': '1.1312e-10'}[f]] + a.split() + H[i].split(), capture_output=True, text=True); o = q.stdout.strip()
        if q.returncode < 0: return   # stopped from outside: leave no file
        open(fn, 'w').write(o or 'STOP')
    elif what == 'cl':
        fn = fcl(tag, *j[2:]); kind, f, e = j[2:]
        if os.path.exists(fn): return
        o = cluster(kind, f, e, law=3, **res, **d); np.savez(fn, K=o[0], b=o[1], mb=o[2], st=o[4], eng=call.eng, led=call.led)
    else:
        import groups as g
        fn = fgr(tag, *j[2:]); st, f, e = j[2:]
        if os.path.exists(fn): return
        t, Mt = g.body(st)[:2]; o = cluster('XCOP', f, e, table=t, Mt=Mt, Rb0=2000., R=g.GRID, z=.02, law=3, **res, **d); np.savez(fn, K=o[0], b=o[1], mb=o[2], eng=call.eng, led=call.led)
    print(*j, f'{time.time() - t0:.0f} s', flush=True)
def jobs(st, tag):
    g = [('gal', tag, f, m, i) for f in A0 for m in ('3e11', '1e11', '1e10', '1e9') for i in (0, 1, 5, 7, 10, 11)]; c = [('cl', tag, k, f, e) for e in (.4, .25, .6, .33, .5, .3) for f in A0 for k in ('XCOP', 'CLASH')]
    if st == 'look': return [('cl', tag, k, 'canonical', .4) for k in ('XCOP', 'CLASH')] + [('gal', tag, 'canonical', '3e11', i) for i in (3, 9)]
    r = [('grp', tag, s, f, e) for e in (.4, .25) for f in A0 for s in (1, 2)]
    if st == 'screen': return [('gal', tag, 'canonical', m, i) for m, i in (('3e11', 3), ('3e11', 9), ('1e11', 9), ('1e9', 3))] + ([] if setting(tag) is None else [('cl', tag, k, 'canonical', e) for e in (.4, .25, .6) for k in ('XCOP', 'CLASH')])
    return {'votegal': g, 'votecl': c, 'groups': r, 'vote': g + c + r}[st]
if __name__ == '__main__':
    L = [jobs(sys.argv[2], t) for t in sys.argv[3:]]; J = [x[i] for i in range(max(map(len, L))) for x in L if i < len(x)]
    with Pool(int(sys.argv[1])) as p:
        for _ in p.imap_unordered(one, J, 1): pass

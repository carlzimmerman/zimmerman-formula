"""GWP1B clusters: one small file per run. python3 grid.py SET PROCS; sets below. Resolution by name: c = 8000+2000 shells, eta 0.1; f = 20000+4000, eta 0.05"""
import os, sys, time
from multiprocessing import Pool
from model import *
RES = dict(c=dict(n=8000, no=2000, eta=.1), f=dict(n=20000, no=4000, eta=.05), t=dict(n=40000, no=8000, eta=.05))
EE = [.4, .25, .6]
def name(res, kind, foot, sc, tau, j, e, tag=''): return os.path.join(EXT, f'{res}_{kind}_{foot}_{sc:g}_{tau:g}_{j}_{e}{tag}.npz')
def cases(s, res):
    if s == 'ctrl': return [(res, k, 'canonical', 0., 0., j, e, '') for j in (.35, .2) for e in EE for k in KIND]
    if s.startswith('L1:'): return [(res, k, f, float(s[3:]), t, .35, e, '_L1') for t in (2., 4.) for e in EE for f in A0 for k in KIND]   # no vote here: loss everywhere
    sc, j = s.split('_') if '_' in s else (s, '0.35')
    return [(res, k, f, float(sc), t, float(j), e, '') for t in (2., 4.) for e in EE for f in A0 for k in KIND]
def one(c):
    fn = name(*c)
    if os.path.exists(fn): return
    res, kind, foot, sc, tau, j, e, tag = c; t0 = time.time()
    kw = dict(push=0) if sc == 0 else dict(sc=sc)
    if tag == '_line': kw['sline'] = 1
    if tag == '_L1': kw['l2'] = 0
    o = cluster(kind, foot, tau, j, e, full=True, **kw, **RES[res]); r, v, m, L = o[-1]
    np.savez(fn, K=o[0], b=o[1], mb=o[2], st=o[4], S=o[5], fs=o[6], fE=o[7], r=r, v=v, m=m, L=L)
    print(os.path.basename(fn), f'{time.time() - t0:.0f} s', 'k', np.round(np.log((o[0] / Klaw(o[1])).mean(0))[[0, 1, 4, 7]], 2), 's', np.round(o[5].mean(0)[[0, 1, 4, 7]]), flush=True)
if __name__ == '__main__':
    res, procs = sys.argv[1], int(sys.argv[2]); todo = [c for s in sys.argv[3:] for c in cases(s, res)]
    with Pool(procs) as p:
        for _ in p.imap_unordered(one, todo, 1): pass
    print('done', len(todo))

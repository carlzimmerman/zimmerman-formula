"""GWP4B clusters: one small file per run. python3 grid.py PROCS SET ...; a case is (resolution, kind, footing, e, changes). No push: footing canonical only, rescaled by score.py"""
import os, sys, time
from multiprocessing import Pool
from model import *
RES = dict(m=dict(n=30000, no=6000, eta=.05), c=dict(n=8000, no=2000, eta=.1), f=dict(n=20000, no=4000, eta=.05), t=dict(n=40000, no=8000, eta=.05))
EE = [.4, .25, .6]
VARS = {'own': {}, 'own10': {}, 'ctrl': dict(push=0, tau=0.), 'tiny': dict(sc=1e-3, fall=0), 'huge': dict(sc=1e7, fall=0), 'hugeold': dict(sc=1e7, fall=0, calm=0)}
def name(res, kind, foot, e, v): return os.path.join(EXT, f'{res}_{v}_{kind}_{"canonical" if v.startswith("ctrl") else foot}_{e}.npz')
def one(c):
    fn = name(*c)
    if os.path.exists(fn): return
    res, kind, foot, e, v = c; t0 = time.time(); kw = dict(VARS[v]); kw.update(dict(sc=SET[v.replace('10', '')](foot) * (10 if v.endswith('10') else 1)) if v.replace('10', '') in SET else {}); tau = kw.pop('tau', 2.); j = kw.pop('j', .35)
    o = cluster(kind, foot, tau, j, e, full=True, **kw, **RES[res]); r, vv, m, L = o[-1]
    np.savez(fn, K=o[0], b=o[1], mb=o[2], st=o[4], S=o[5], fs=o[6], fE=o[7], r=r, v=vv, m=m, L=L, band=call.band)
    print(os.path.basename(fn), f'{time.time() - t0:.0f} s', 'k', np.round(np.log((o[0] / Klaw(o[1])).mean(0))[[0, 1, 4, 7]], 2), 's', np.round(o[5].mean(0)[[0, 1, 4, 7]]), flush=True)
if __name__ == '__main__':          # SET = resolution:variant:number of histories
    todo = []
    for s in sys.argv[2:]:
        res, v, ne = s.split(':'); todo += [(res, k, f, e, v) for e in EE[:int(ne)] for f in (['canonical'] if v.startswith('ctrl') else A0) for k in KIND]
    os.nice(5)
    with Pool(int(sys.argv[1])) as p:
        for _ in p.imap_unordered(one, todo, 1): pass
    print('done', len(todo))

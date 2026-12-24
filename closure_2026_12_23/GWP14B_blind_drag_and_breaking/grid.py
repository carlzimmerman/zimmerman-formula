"""GWP14B clusters: one small file per run. python3 grid.py PROCS VARIANT:number of histories ... ctrl: ordinary halos, all charge free from the start: footing canonical only, rescaled by score.py"""
import os, sys, time
from multiprocessing import Pool
from model import *
EE = [.4, .25, .6, .33, .5, .3, .55]
VARS = {'vote': {}, 'ctrl': dict(allfree=1), 'nobreak': dict(wb=1e30)}
ROWS = {'seed2': dict(seed=2), 'seed3': dict(seed=3), 'half': dict(wid=.025, eta=.025, dtmax=.01), 'drag50': dict(q=.1), 'drag112': dict(q=.225), 'K333': dict(k=1000 / 3, q=.225), 'K750': dict(k=750., q=.1), 'wb800': dict(wb=800.), 'wb1000': dict(wb=1000.), 'rdir': dict(rdir=1)}
VARS.update(ROWS)
def setting(foot, kw):
    return {**SETTING, **kw}
def name(kind, foot, e, v): return os.path.join(EXT, f'cl_{v}_{kind}_{"canonical" if v.startswith("ctrl") else foot}_{e}.npz')
def one(c):
    fn = name(*c)
    if os.path.exists(fn): return
    kind, foot, e, v = c; t0 = time.time(); o = cluster(kind, foot, e, full=True, **setting(foot, VARS[v])); r, vv, m, L = o[-1]
    np.savez(fn, K=o[0], b=o[1], mb=o[2], st=o[4], r=r, v=vv, m=m, L=L, eng=call.eng, f=call.f, led=call.led); print(os.path.basename(fn), f'{time.time() - t0:.0f} s', flush=True)
if __name__ == '__main__':
    todo = []
    for s in sys.argv[2:]:
        v, ne = s.split(':'); todo += [(k, f, e, v) for e in EE[:int(ne)] for f in (['canonical'] if v.startswith('ctrl') else A0) for k in KIND]
    os.nice(10)
    with Pool(int(sys.argv[1])) as p:
        for _ in p.imap_unordered(one, todo, 1): pass

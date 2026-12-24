"""GWP13B clusters: one small file per run. python3 grid.py PROCS VARIANT:number of histories ... No push: footing canonical only, rescaled by score.py"""
import os, sys, time
from multiprocessing import Pool
from model import *
EE = [.4, .25, .6, .33, .5]
VARS = {'vote': {}, 'seed2': dict(seed=2), 'half': dict(wid=.025, eta=.025, dtmax=.01), 'nobreak': dict(wb=1e30), 'ctrl': dict(push=0)}
# no vote, asked after the voting runs were read: is a miss at histories 0.25 and 0.6 firm?
VARS.update({'seed3': dict(seed=3), 'shells2': dict(n=40000, no=8000), 'rmin5': dict(rmin=5.)})
def setting(foot, kw):
    k, wb = SETTING[foot]; q = dict(k=k, wb=wb); q.update(kw)
    if not q.get('push', 1): q['k'] = 0.
    return q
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

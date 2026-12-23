"""GWP1B hostile questions on clusters, at coarse resolution, no vote. python3 probes.py PROCS -> probes_*.npz; then score via probegrade.py"""
import os, sys
from multiprocessing import Pool
from modelx import *
B = dict(n=8000, no=2000, eta=.1, sc=250.)
V = {'as voted': {}, 'power 4': dict(ex=4.), 'power 2': dict(ex=2.), 'window 1 per cent': dict(swin=.01), 'window 10 per cent': dict(swin=.1),
     'spread about a line': dict(sline=1), 'loss everywhere (L1)': dict(l2=0), 'loss where s below s_c, push on or not': dict(l2=2), 'the same, tau 4': dict(l2=2, tau=4.)}
def fn(v, k, f, e): return os.path.join(EXT, 'probe_' + v.replace(' ', '_') + f'_{k}_{f}_{e}.npz')
def one(c):
    v, k, f, e = c
    if os.path.exists(fn(*c)): return
    kw = {**B, 'tau': 2., **V[v]}; tau = kw.pop('tau'); o = cluster(k, f, tau, .35, e, full=True, **kw); r, vv, m, L = o[-1]
    np.savez(fn(*c), K=o[0], b=o[1], S=o[5], fs=o[6], fE=o[7], r=r, v=vv, m=m, L=L); print(c, flush=True)
if __name__ == '__main__':
    todo = [(v, k, f, e) for v in V if v in sys.argv[2:] or len(sys.argv) < 3 for f in A0 for e in (.4, .25) for k in KIND]
    with Pool(int(sys.argv[1])) as p:
        for _ in p.imap_unordered(one, todo, 1): pass
    print('done')

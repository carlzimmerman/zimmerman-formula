"""KNP1B: GWP14B's grid.py with this lane's variants; vote and ctrl are read from GWP14B's folder and never run. GWP14B clusters: one small file per run. python3 grid.py PROCS VARIANT:number of histories ... ctrl: ordinary halos, all charge free from the start: footing canonical only, rescaled by score.py"""
import os, sys, time
from multiprocessing import Pool
from model import *
EE = [.4, .25, .6, .33, .5, .3, .55]
VARS = {'vote': {}, 'ctrl': dict(allfree=1), 'q1': dict(p=1., rate=1, q=1.), 'q45': dict(p=1., rate=1, q=.45)}
VARS.update({v + 's2': dict(VARS[v], seed=2) for v in ('q1', 'q45')}); ROWS = {v: VARS[v] for v in ('q1', 'q45', 'q1s2', 'q45s2')}
STORED = ('vote', 'ctrl', 'nopush'); OLD = os.path.join(HERE, '..', '..', '_external_data', 'gwp14b')   # GWP14B's runs, read only
def setting(foot, kw):
    return {**SETTING, **kw}
def name(kind, foot, e, v): return os.path.join(OLD if v in STORED else EXT, f'cl_{v}_{kind}_{"canonical" if v.startswith("ctrl") else foot}_{e}.npz')
def one(c):
    fn = name(*c)
    if os.path.exists(fn) or c[3] in STORED: return
    kind, foot, e, v = c; t0 = time.time(); o = cluster(kind, foot, e, full=True, **setting(foot, VARS[v])); r, vv, m, L = o[-1]
    np.savez(fn, K=o[0], b=o[1], mb=o[2], st=o[4], r=r, v=vv, m=m, L=L, eng=call.eng, f=call.f, led=call.led); print(os.path.basename(fn), f'{time.time() - t0:.0f} s', flush=True)
if __name__ == '__main__':
    todo = []
    for s in sys.argv[2:]:
        v, ne = s.split(':'); todo += [(k, f, e, v) for e in EE[:int(ne)] for f in (['canonical'] if v.startswith('ctrl') else A0) for k in KIND]
    os.nice(5)
    with Pool(int(sys.argv[1])) as p:
        for _ in p.imap_unordered(one, todo, 1): pass

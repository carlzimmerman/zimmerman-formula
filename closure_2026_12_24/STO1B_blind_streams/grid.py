"""STO1B clusters, from GWP14B's file: one small file per run. python3 grid.py PROCS VARIANT:number of histories ... ctrl: ordinary halos, all charge free from the start: footing canonical only, rescaled by score.py"""
import os, sys, time
from multiprocessing import Pool
from model import *
EE = [.4, .25, .6, .33, .5, .3, .55]
VARS = {'vote': dict(still=1 / 6, both0=1), 'choice1': dict(still=1 / 6), 'oldlaw': dict(both0=1), 'none': dict(still=1e9, both0=1)}   # vote: the page; choice1: no meeting of two shells that both spread; oldlaw: GWP14's law again, for the shares that move; old_...: GWP14B's stored runs
S2 = dict(still=1 / 6, both0=1, q=.45)
VARS.update({'s2': S2, 's2_choice1': {**S2, 'both0': 0}, 's2_seed2': {**S2, 'seed': 2}, 's2_half': {**S2, 'wid': .025, 'eta': .025, 'dtmax': .01}, 's2_q30': {**S2, 'q': .3}, 's2_q60': {**S2, 'q': .6}, 's2_wb800': {**S2, 'wb': 800.}, 's2_wb1000': {**S2, 'wb': 1000.}, 's2_twelfth': {**S2, 'still': 1 / 12}, 's2_third': {**S2, 'still': 1 / 3}})   # STO2
def setting(foot, kw):
    return {**SETTING, **kw}
def name(kind, foot, e, v):
    old = v.startswith(('old_', 'ctrl')); v = v[4:] if v.startswith('old_') else v; return os.path.join(OLD if old else EXT, f'cl_{v}_{kind}_{"canonical" if v.startswith("ctrl") else foot}_{e}.npz')
def one(c):
    fn = name(*c)
    if os.path.exists(fn): return
    kind, foot, e, v = c; t0 = time.time(); o = cluster(kind, foot, e, full=True, **setting(foot, VARS[v])); r, vv, m, L = o[-1]
    np.savez(fn, K=o[0], b=o[1], mb=o[2], st=o[4], r=r, v=vv, m=m, L=L, eng=call.eng, f=call.f, led=call.led, mov=call.mov, rest=call.rest); print(os.path.basename(fn), f'{time.time() - t0:.0f} s', flush=True)
if __name__ == '__main__':
    todo = []
    for s in sys.argv[2:]:
        v, ne = s.split(':'); todo += [(k, f, e, v) for e in EE[:int(ne)] for f in (['canonical'] if v.startswith('ctrl') else A0) for k in KIND]
    os.nice(10)
    with Pool(int(sys.argv[1])) as p:
        for _ in p.imap_unordered(one, todo, 1): pass

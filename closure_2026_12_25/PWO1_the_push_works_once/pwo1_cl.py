"""PWO1, test 2: clusters and groups (FROZEN_CRITERIA.md section 3.2). GWP14B's model.py, grid.py, groups.py and score.py, text read only, on this lane's build of its shell program.
python3 -B pwo1_cl.py run WORKERS SET ... ; SET = known, vote, strength. One small file per run in _external_data/pwo1/cl. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import ctypes, os, sys, time, types
import numpy as np
from multiprocessing import Pool
H = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(H + '/../..'); E = ROOT + '/_external_data/pwo1'; GB = ROOT + '/closure_2026_12_23/GWP14B_blind_drag_and_breaking'; os.makedirs(E + '/cl', exist_ok=True)
def mod(name, text):
    m = types.ModuleType(name); m.__file__ = GB + '/' + name + '.py'; sys.modules[name] = m; exec(compile(text, m.__file__, 'exec'), m.__dict__); return m
def rep(s, a, b): assert s.count(a) == 1, (s.count(a), a[:60]); return s.replace(a, b)
t = open(GB + '/model.py').read(); a, b = t.index('LIB, SRC = '), t.index('lib = C.CDLL(LIB)'); model = mod('model', t[:a] + "LIB = %r\n" % (E + '/shell.so') + t[b:]); lib = model.lib
sys.path.insert(0, GB); import grid
g = open(GB + '/groups.py').read(); groups = mod('groups', g[:g.index("if __name__ == '__main__':")])
par = {n: (ctypes.c_int if n in ('PWO_MODE', 'PWO_WIN') else ctypes.c_double).in_dll(lib, n) for n in ('PWO_TH', 'PWO_S', 'PWO_EF', 'PWO_MODE', 'PWO_WIN')}; led = (ctypes.c_double * 8).in_dll(lib, 'PWO_OUT')
KEY = 'kind foot e T s mode free'.split()
def J(kind, foot, e, T, s=1., mode=0, free=0): return (kind, foot, e, T, s, mode, free)
fn = lambda c: E + '/cl/%s_%s_%g_T%g_s%g_m%d_f%d.npz' % c
def one(c):
    if os.path.exists(fn(c)): return
    kind, foot, e, T, s, mode, free = c; t0 = time.time(); par['PWO_TH'].value = T; par['PWO_S'].value = s; par['PWO_MODE'].value = mode; kw = dict(model.SETTING, allfree=free)
    if kind.startswith('grp'): tb, Mt = groups.body(int(kind[3:]))[:2]; o = model.cluster('XCOP', foot, e, table=tb, Mt=Mt, Rb0=2000., R=groups.GRID, z=.02, **kw)
    else: o = model.cluster(kind, foot, e, **kw)
    np.savez(fn(c) + '.tmp.npz', K=o[0], b=o[1], mb=o[2], st=o[4], eng=model.call.eng, led=model.call.led, hand=np.array(led[:])); os.replace(fn(c) + '.tmp.npz', fn(c)); print(os.path.basename(fn(c)), '%.0f s' % (time.time() - t0), 'hand', ' '.join('%.4g' % x for x in led[:]), flush=True)
TT = (2.65, 4.75, 8.25); FF = ('canonical', 'alt')
SETS = {'vote': [J(k, f, e, T) for f in FF for T in TT for e in (.4, .25, .6) for k in ('XCOP', 'CLASH')] + [J('grp%d' % b, f, e, T) for f in FF for T in TT for e in (.4, .25) for b in (1, 2)],
        'known': [J(k, 'canonical', .4, T) for T in (50., .12) for k in ('XCOP', 'CLASH')] + [J('grp1', 'canonical', .4, T) for T in (50., .12)],
        'strength': [J(k, f, e, T, s=s) for f in FF for s in (.7, .5) for T in (2.65, 4.75) for e in (.4, .25, .6) for k in ('XCOP', 'CLASH')] + [J('grp%d' % b, f, e, T, s=s) for f in FF for s in (.7, .5) for T in (2.65, 4.75) for e in (.4, .25) for b in (1, 2)]}
if __name__ == '__main__' and len(sys.argv) > 3 and sys.argv[1] == 'run':
    os.nice(12)
    with Pool(int(sys.argv[2])) as p:
        for _ in p.imap_unordered(one, [c for s in sys.argv[3:] for c in SETS[s]], 1): pass
    print('done')

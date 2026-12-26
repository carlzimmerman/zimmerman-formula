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
if __name__ == '__main__' and sys.argv[1] == 'grade':
    OUT = []; say = lambda x='': (print(x), OUT.append(x)); tx = open(GB + '/score.py').read(); vf = lambda v: (float(v.split('_')[0][1:]), float(v.split('_')[1][1:]))      # v = T2.65_s1
    S = {'__file__': GB + '/score.py', '__name__': 'score'}; exec(compile(tx[:tx.index("if __name__ == '__main__':")], GB + '/score.py', 'exec'), S); old = S['name']; S['name'] = lambda kind, foot, e, v: fn(J(kind, foot, e, *vf(v))) if v[0] == 'T' else old(kind, foot, e, v)
    og = groups.fn; groups.fn = lambda v, st, f, e: fn(J('grp%d' % st, f, e, *vf(v))) if v[0] == 'T' else og(v, st, f, e); L = lambda c: ' | '.join('e %g: at 100 kpc %+.2f (X-COP %+.2f, CLASH %+.2f), at 300 %+.2f' % (e, *a[:3], b[0]) for e, (a, b) in c.items())
    say('PWO1, test 2: clusters and groups. GWP14B\'s own statistic: (real less run) in errors; FITS = history 0.4 and one of 0.25, 0.6 inside 3 errors on every number. Groups AGREE = the miss of gas alone and gas doubled brackets, or comes within, 0.10 dex')
    ks = [('XCOP', 'cl'), ('CLASH', 'cl')]; r = [np.abs(np.load(fn(J(k, 'canonical', .4, T)))['K'] / np.load(ROOT + '/_external_data/gwp14b/cl_%s_%s_canonical_0.4.npz' % (v, k))['K'] - 1).max() for T, v in ((50., 'vote'), (.12, 'ctrl')) for k, _ in ks] + [np.abs(np.load(fn(J('grp1', 'canonical', .4, T)))['K'] / np.load(ROOT + '/_external_data/gwp14b/grp_%s_1_canonical_0.4.npz' % v)['K'] - 1).max() for T, v in ((50., 'vote'), (.12, 'nopush'))]
    say('%s known answer 7: later than today gives GWP14B\'s runs back, from the start its ordinary halos: largest departure %.1e' % ('PASS' if max(r) < 1e-6 else 'FAIL', max(r))); W = {}
    for f in FF:
        for v in ['vote', 'ctrl'] + ['T%g_s%g' % (T, s) for s in (1, .7, .5) for T in TT]:
            c = {e: x for e, x in S['hist'](v, f).items() if e in (.4, .25, .6)}
            if len(c) < 3: continue
            w = S['word'](c); g = {}; gv = {'vote': 'vote', 'ctrl': 'nopush'}.get(v, v)
            for e in (.4, .25):
                if groups.have(gv, f, e): a, b = groups.miss(gv, 1, f, e), groups.miss(gv, 2, f, e); lo, hi = sorted((a[0], b[0])); g[e] = (lo <= .1 and hi >= -.1, a[0], b[0])
            ok = w == 'FITS' and len(g) == 2 and all(x[0] for x in g.values()); W[f + '|' + v] = bool(ok); say('%-9s %-10s %s | clusters %s: %s | groups %s' % (f, {'vote': 'law kept', 'ctrl': 'ordinary'}.get(v, v), 'PASS' if ok else 'no', w, L(c), '; '.join('e %g %s (gas alone %+.3f, doubled %+.3f)' % (e, 'AGREE' if x[0] else 'MISS', x[1], x[2]) for e, x in g.items())))
            if v[0] == 'T': h = [np.load(fn(J(k, f, .4, *vf(v))))['hand'] for k in ('XCOP', 'CLASH')]; say('            hand-over at history 0.4, X-COP and CLASH: push\'s energy over motion it became %s; charge under the push %s e12 Msun, out to %s kpc' % (' '.join('%.3g/%.3g' % (x[0], x[1]) for x in h), ' '.join('%.3g' % x[3] for x in h), ' '.join('%.0f' % x[2] for x in h)))
    import json; json.dump(W, open(E + '/cl/words.json', 'w')); say('PWO1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled'); open(H + '/pwo1_cl.out', 'w').write('\n'.join(OUT) + '\n')

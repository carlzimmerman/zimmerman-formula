"""GWP18B discs. python3 -W ignore -B discs.py known | made | A PROCS | B | more PROCS | corner PROCS
known: known answers 1 to 4 on stored points and made-up speeds; made: what the reading says to noiseless speeds of two other truths; A: GSH1's discs and their two halves; B: SWI2's last rings; more: attacks after the word, no vote.
GSH1's judge and SWI2's slope are called as they are. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json; sys.dont_write_bytecode = True; mode, NPR = (sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 1) if __name__ == '__main__' else ('worker', 1); ARGV = sys.argv[:]
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ[v] = '1'
from model import *; from multiprocessing import Pool; import math; LG = []
sys.path[:0] = [os.path.join(ROOT, 'closure_2026_12_22', 'GSH1_gas_share_of_equal_discs'), os.path.join(ROOT, 'closure_2026_12_23', 'SWI2_star_discs_from_images')]
sys.argv = ['x', '-', '-']; import gsh1 as G, swi2 as W; S = W.S; sys.argv = ARGV; sys.dont_write_bytecode = True
def P(s=''): print(s, flush=True); LG.append(s)
def end(n): P('GWP18B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled'); open(os.path.join(HERE, n + '.out'), 'w').write('\n'.join(LG) + '\n')
_old = G.D.fore
G.D.fore = lambda T, model, a0, **k: model.logv(T) if isinstance(model, Law) else _old(T, model, a0, **k)
A17, B17, C17 = (json.load(open(os.path.join(ROOT, 'closure_2026_12_23', 'GWP17_when_the_charge_runs_out', 'gwp17_%s.json' % x))) for x in 'ABC')
HALF = dict(all={}, low=dict(mmax=10.25), high=dict(mmin=10.25)); _s = {}
def discs(h):
    if h not in _s: _s[h] = G.sample(**HALF[h])
    return dict(_s[h])
def judge(h, m, ft, v=None, seed=3102):
    t = discs(h)
    if v is not None: t['v'] = v
    j = G.judge(t, m, G.P.A0[ft], np.random.default_rng(seed)); return dict(z=j['z'], beta=j['beta'], err=j['err'], thirds=j['thirds'])
# --- SWI2's galaxies: own weighing of the stars, with the model true
_g = {}
def gals():
    if not _g:
        L = W.light()
        for w in W.SM: _g[w] = S.pack(W.dress(w, L))
    return _g
def last_ring(o, f, V=None):
    """log speed at the last ring less the forecast; star mass free from 1/6 to 6 times the listed one, weighed by the inside rings"""
    V = o['V'] if V is None else V; on = o['on']; r = np.where(on, o['r'], 1.); n = np.arange(len(r)); l = o['last']; lv = np.log10(np.maximum(V, 1)); s2 = (o['eV'] / np.maximum(o['V'], 1) / math.log(10)) ** 2 + .03 ** 2; C, E = [], []
    for u in S.U:
        q = 10 ** u; st, gs = o['st'] * q, o['gs']; bad = st + gs <= 1; T = dict(r=r, st=np.where(bad, 1., st), gs=np.where(bad, 0., gs), Ms=np.repeat(o['Ms'][:, None] * q, r.shape[1], 1), Mg=np.repeat(o['Mg'][:, None], r.shape[1], 1)); e = lv - f(T)
        C.append(np.where(o['i'], e * e / s2, 0).sum(1)); E.append(e[n, l])
    C, E = np.array(C), np.array(E); w = np.exp(-.5 * (C - C.min(0))); return (w * E).sum(0) / w.sum(0)
def slopeB(ft, f, V=None, noise=True):
    """joined slope, its error (the law's), and the slope of each sample"""
    R = W.ld('swi2_t0.json')[ft]; J = W.join(R); w = np.array([J['each'][k][1] ** -2 for k in W.SM]); w = w / w.sum(); b = [S.slope(last_ring(gals()[k], f, None if V is None else V[k]), gals()[k])[0] - noise * R[k]['false'][0] for k in W.SM]; return float(w @ b), J['eb'], b
grid = [(e, l) for e in ETA for l in LAM]
CORNER = [(ft, e, .47, mid) for ft in FT for mid in (.7, .75, .8, .9) for e in (1.5, 1.75, 2., 2.25, 2.5)]
def corner(j): ft, e, l, mid = j; return judge('all', Law(ft, e, l, mid=mid), ft)['z']
def piece(j):
    h, ft, v, k = j; o = {}
    for e, l in grid: o['%g,%g' % (e, l)] = judge(h, Law(ft, e, l, **VAR.get(v, {}), **k), ft)
    return h, ft, v, o
if mode == 'known':
    ok = []; t_ = lambda c, s: (ok.append(bool(c)), P(('PASS ' if c else 'FAIL ') + s)); C_ = {}
    for ft in FT:
        for a in AA:
            p, q = curve(ft, 1e10, XA[0], a), curve(ft, 1e11, XA[0], a); i = (LX >= np.log(.01)) & (LX <= np.log(.3)); d = np.array([np.abs(curve(ft, 1e10, X, a) - curve(ft, 1e11, X, a))[i] for X in XA if X < 30 or a in (.5, 1.)]); t_(d.mean() < .04, '(3) %s, growth %g: runs of 1e10 and 1e11 Msun differ by %.3f dex on the mean, %.3f at most' % (ft, a, d.mean(), d.max()))
        d = np.array([[curve(ft, M, X, a) - curve(ft, M, X, a, 'gwp16') for M in MM] for X in XA for a in (.5, 1.)])[..., (LX >= np.log(.01)) & (LX <= np.log(.3))]; P('     beside: these halos less GWP16\'s at growths 0.5 and 1, %s: mean %+.4f dex, mean size %.4f, largest %.3f' % (ft, d.mean(), np.abs(d).mean(), np.abs(d).max()))
    for ft in FT:
        for h, s, b0 in (('all', 3102, json.load(open(os.path.join(G.HERE, 'gsh1.json')))[ft]['models']['law']), ('high', 3209, json.load(open(os.path.join(G.HERE, 'gsh1_variants_9-12.json')))['x9|' + ft]['models']['law']), ('low', 3210, json.load(open(os.path.join(G.HERE, 'gsh1_variants_9-12.json')))['x10|' + ft]['models']['law'])): j = judge(h, Law(ft, bare=True), ft, seed=s); t_(abs(j['beta'] - b0['beta']) < .001 and abs(j['err'] - b0['err']) < .002, '(0) %s, %s discs, no miss at all: beta %+.4f +- %.4f, GSH1 stored %+.4f +- %.4f' % (ft, h, j['beta'], j['err'], b0['beta'], b0['err']))
        b, e, _ = slopeB(ft, Law(ft, bare=True).logv); J = W.join(W.ld('swi2_t0.json')[ft]); t_(abs(b - J['b']) < .001, '(0) %s, no miss at all: slope %+.4f, SWI2 stored %+.4f +- %.4f' % (ft, b, J['b'], J['eb']))
        for e in (0., 2.):
            m = Law(ft, e, 0., src='gwp16', flat=True); j = judge('all', m, ft); a = A17[ft][''][str(e)]; t_(abs(j['beta'] - a['beta']) < .002, '(1) %s, eta %g, GWP16\'s runs, mean of growths: A beta %+.4f (GWP17 %+.4f), errors %+.2f (%+.2f)' % (ft, e, j['beta'], a['beta'], j['z'], a['z']))
            b, eb, _ = slopeB(ft, m.logv); a = B17[ft][''][str(e)]; t_(abs(b - a['b']) < .002, '(1) %s, eta %g: B slope %+.4f (GWP17 %+.4f), errors %+.2f (%+.2f)' % (ft, e, b, a['b'], b / eb, a['z']))
    for ft in FT:
        t = discs('all'); rg = np.random.default_rng(1801); m, m0, mm = Law(ft, 3., .47), Law(ft, 3., 0.), Law(ft, 3., -.47); o = []; clean = G.fore(dict(t, eg=t['eg'] * 0), m, G.P.A0[ft], e=1e-6)
        for _ in range(4):
            n = len(clean); u = dict(t, ms=t['ms'] + .12 * rg.normal(size=n), mg=t['mg'] + .06 * rg.normal(size=n), eg=np.full(n, .06)); u.pop('sl', None); u['mb'] = np.log10(10 ** u['ms'] + 10 ** u['mg']); u['x'] = u['mg'] - u['ms'] - G.mid(np.clip(u['mb'], 8.5, 11.5)); v = clean + .06 * rg.normal(size=n); o.append([G.beta(v - G.fore(u, q, G.P.A0[ft]), u['x'], u['mb']) for q in (m, m0, mm, 'law')])
        s = np.std(o, 0) / 2; o = np.mean(o, 0); t_(abs(o[0]) < .01 and o[1] < o[0], '(2) %s, made-up speeds with eta 3, lam 0.47: read with this model %+.4f +- %.4f, with lam 0 %+.4f, with lam -0.47 %+.4f, with the law alone %+.4f' % (ft, o[0], s[0], *o[1:]))
        lw = Law(ft, bare=True); va = G.fore(discs('all'), 'law', G.P.A0[ft]); L_ = {k: 10 ** lw.logv(dict(r=np.where(o_['on'], o_['r'], 1.), st=np.maximum(o_['st'], 1.), gs=np.where(o_['st'] + o_['gs'] > 1, o_['gs'], 0.), Ms=0, Mg=0)) for k, o_ in gals().items()}
        for e in (2., 3.): a = [G.beta(va - G.fore(discs('all'), Law(ft, e, l), G.P.A0[ft]), discs('all')['x'], discs('all')['mb']) for l in (0., -.47)]; b = [slopeB(ft, Law(ft, e, l).logv, L_, False)[0] for l in (0., -.47)]; t_(a[1] < a[0] and b[1] < b[0], '(4) SABOTAGE on made-up speeds of the law alone, %s, eta %g: A with lam 0 %+.4f, with lam -0.47 %+.4f; B %+.4f, %+.4f' % (ft, e, *a, *b))
    P('KNOWN ANSWERS OF THE DISCS: ' + ('ALL PASS' if all(ok) else '%d FAIL' % (len(ok) - sum(ok)))); end('known_discs')
if mode == 'made':
    R = {}
    for ft in FT:
        R[ft] = {}; a0 = G.P.A0[ft]
        for tr in ('law', 'lensing'):
            t = discs('all'); va = G.fore(t, tr, a0); V = {}
            for k, o in gals().items(): st, gs = o['st'], o['gs']; b = st + gs > 1; T = dict(r=np.where(o['on'], o['r'], 1.).ravel(), st=np.where(b, st, 1.).ravel(), gs=np.where(b, gs, 0.).ravel(), Ms=np.repeat(o['Ms'], st.shape[1]), Mg=np.repeat(o['Mg'], st.shape[1])); V[k] = 10 ** _old(T, tr, a0).reshape(st.shape)
            za = [[judge('all', Law(ft, e, l), ft, va)['z'] for l in LAM] for e in ETA]; zb = [[(lambda x: x[0] / x[1])(slopeB(ft, Law(ft, e, l).logv, V, False)) for l in LAM] for e in ETA]; w = word([za, zb]); R[ft][tr] = dict(A=za, B=zb, word=w)
            P('[%s] truth %s, speeds without noise; A and B alone: %s, least lam %s, best point eta %.1f lam %.2f (A %+.1f, B %+.1f); errors at the listed points:' % (ft, 'the law on ordinary matter alone' if tr == 'law' else 'halos tied to star mass (lensing)', w['word'], w['least'], w['best']['eta'], w['best']['lam'], *w['best']['z']))
            for n, z in (('A', za), ('B', zb)): P('\n'.join('   %s eta %-4g lam %s: %s' % (n, e, ' '.join('%g' % l for l in LAM), ' '.join('%+.1f' % x for x in q)) for e, q in zip(ETA, z)))
    json.dump(R, open(os.path.join(HERE, 'made_discs.json'), 'w'), indent=0); end('made_discs')
if mode == 'A':
    assert 'DISCS: ALL PASS' in open(os.path.join(HERE, 'known_discs.out')).read()
    J = [(h, ft, v, {}) for v in VAR for h in HALF for ft in FT]; R = {}
    with Pool(NPR) as p:
        for h, ft, v, o in p.imap_unordered(piece, J): R['%s|%s|%s' % (h, ft, v)] = o; json.dump(R, open(os.path.join(EXT, 'A.part.json'), 'w')); print(h, ft, v, len(R), 'of', len(J), flush=True)
    for h in HALF:
        for ft in FT:
            P('[%s] %s discs, beta over its error; rows eta, columns lam %s' % (ft, dict(all='all', low='below 10^10.25', high='above 10^10.25')[h], ' '.join('%g' % l for l in LAM)))
            for e in ETA: q = [R['%s|%s|' % (h, ft)]['%g,%g' % (e, l)] for l in LAM]; P('   eta %-4g %s | beta %s | middle miss in gas-poor and gas-rich third at lam 0.47: %+.3f %+.3f' % (e, ' '.join('%+.2f' % x['z'] for x in q), ' '.join('%+.3f' % x['beta'] for x in q), q[3]['thirds'][0], q[3]['thirds'][2]))
    for ft in FT:
        for e in (2., 3.): a = [judge('all', Law(ft, e, l), ft)['beta'] for l in (0., -.47)]; P('%s (4) SABOTAGE on the sky, A, %s, eta %g: beta with lam 0 %+.4f, with lam -0.47 %+.4f' % ('PASS' if a[1] < a[0] else 'FAIL', ft, e, *a))
    json.dump(R, open(os.path.join(HERE, 'read_A.json'), 'w'), indent=0); end('read_A')
if mode == 'B':
    assert 'DISCS: ALL PASS' in open(os.path.join(HERE, 'known_discs.out')).read(); R = {}
    for ft in FT:
        for v in VAR:
            o = {}
            for e, l in grid: b, eb, each = slopeB(ft, Law(ft, e, l, **VAR[v]).logv); o['%g,%g' % (e, l)] = dict(b=b, z=b / eb, each=each)
            R[ft + '|' + v] = o
        P('[%s] SWI2\'s last rings, slope over its error; rows eta, columns lam %s' % (ft, ' '.join('%g' % l for l in LAM)))
        for e in ETA: q = [R[ft + '|']['%g,%g' % (e, l)] for l in LAM]; P('   eta %-4g %s | slope %s' % (e, ' '.join('%+.2f' % x['z'] for x in q), ' '.join('%+.4f' % x['b'] for x in q)))
        for e in (2., 3.): a = [slopeB(ft, Law(ft, e, l).logv)[0] for l in (0., -.47)]; P('%s (4) SABOTAGE on the sky, B, %s, eta %g: slope with lam 0 %+.4f, with lam -0.47 %+.4f' % ('PASS' if a[1] < a[0] else 'FAIL', ft, e, *a))
    json.dump(R, open(os.path.join(HERE, 'read_B.json'), 'w'), indent=0); end('read_B')
if mode == 'more':
    MORE = {'smooth curves between the runs': dict(smooth=True), "GWP16's own runs, growth held in 0.5 to 1": dict(src='gwp16'), 'every halo again with a second seed': dict(src='own2')}; J = [('all', ft, '', k) for k in MORE.values() for ft in FT]; R = {}
    with Pool(NPR) as p: O = p.map(piece, J, chunksize=1)
    for (h, ft, v, o), k in zip(O, [n for n in MORE for ft in FT]):
        R[ft + '|' + k] = [[[o['%g,%g' % (e, l)]['z'] for l in LAM] for e in ETA], [[(lambda x: x[0] / x[1])(slopeB(ft, Law(ft, e, l, **MORE[k]).logv)) for l in LAM] for e in ETA]]
    json.dump(R, open(os.path.join(EXT, 'more_AB.json'), 'w'))
if mode == 'corner':
    with Pool(NPR) as p: O = p.map(corner, CORNER, chunksize=2)
    json.dump([[*j, z, (lambda x: x[0] / x[1])(slopeB(j[0], Law(j[0], j[1], j[2], mid=j[3]).logv))] for j, z in zip(CORNER, O)], open(os.path.join(EXT, 'corner_AB.json'), 'w'))

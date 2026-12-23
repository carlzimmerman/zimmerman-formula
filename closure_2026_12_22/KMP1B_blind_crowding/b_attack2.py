"""AFTER THE FACT, second pass: line shape, leaked gas share, signal strength, planted slopes with more taken out."""
import sys, json, os
from b_lib import *
foot = sys.argv[1]; a0 = A0[foot]; log = Log('b_attack2_%s.out' % foot); big = Big(); R = {}
log('ALL OF THIS IS AFTER THE FACT.', foot); F, A, Nw = load('F'), load('A'), load('N')
for d in (F, A, Nw):
    d['size'] = np.log10(d.d26*d.D); d['conc'] = np.log10(np.clip(d.rr/(30*d.d26), .02, 2)); d['shape'] = np.clip(np.log10(np.maximum(d.W20, 1)/d.W), 0, .6); d['sers'] = np.clip(d.sersic, .3, 6)
log('W20 missing or under W50: FASHI', int((F.W20 < F.W).sum()), 'ALFALFA', int((A.W20 < A.W).sum()))
mk = lambda dF=F, dA=A, **k: (Prep(dF, 'F', a0, big, **k), Prep(dA, 'A', a0, big, **k))
def put(tag, sl, names=('FASHI', 'ALFALFA', 'both')):
    r = result(sl); R[tag] = r; log('%-40s ' % tag + '  '.join('%s %+.4f +- %.4f z %+.2f n %d' % (n[:4], o['q'], o['err'], o['z'], o['n']) for n, o in zip(names, r)))
M = mk(); put('main', both(*M)); 
put('shape and size out', both(*mk(extra=('shape', 'size'))))
five = ('col', 'size', 'conc', 'sers', 'shape'); five = ('gr',)+five[1:]
P5 = mk(extra=five); rng = np.random.default_rng(3)
def redo(p, e): p2 = takeout(p.X, p.k, p.g, e, p.cut); return p2[0]*p2[1]/p.s
for tag, P in (('plain', M), ('five more out', P5)):
    sl = [p.slope(boot=False) for p in P]; o = []
    for _ in range(60):
        o.append([s.q(redo(p, p.X@p.b+p.u_[perm(p.g, rng)]*p.s-.13*p.S*np.where(p.use, p.y, .3))[p.use]) for s, p in zip(sl, P)])
    o = np.array(o).mean(0)/-.13; log('  planted -0.13 on shuffled misses,', tag, ': share back FASHI %.3f ALFALFA %.3f' % tuple(o))
# line shape: does the miss itself follow it, and is the slope there in each half?
for p in M:
    s = p.d['shape'].values; u = p.use; c = p.k*1; m = np.array([np.median(s[u & (c == i)]) if (u & (c == i)).any() else 0 for i in range(10)])[c]; p.sh = s > m
put('sharp-edged half (W20/W50 low for mass)', both(M[0], M[1], M[0].use & ~M[0].sh, M[1].use & ~M[1].sh)); put('soft-edged half', both(M[0], M[1], M[0].use & M[0].sh, M[1].use & M[1].sh))
# gas share left out altogether, to bound a leak through its error
def nox(p):
    k = [i for i in range(p.X.shape[1]) if abs(np.corrcoef(p.X[:, i], p.d.x)[0, 1]) < .99 and abs(np.corrcoef(p.X[:, i], ((p.d.x-p.d.x.mean()))**2)[0, 1]) < .9]
    k = [i for i in k if not np.allclose(p.X[:, i], ((p.d.x-p.d.x.mean())/p.d.x.values.std())**2)]
    p.X = p.X[:, k]; p.u_, p.s, p.b = takeout(p.X, p.k, p.g, p.e, p.cut); return p
put('gas share not taken out', both(*[nox(p) for p in mk()]))
for n, d in (('FASHI', F), ('ALFALFA', A)):
    v = d.x.var(); log('  ', n, 'scatter of x %.3f, listed-error part about 0.14, share of its variance %.2f' % (v**.5, .14**2/v))
for lo, hi in ((12, 18), (18, 30), (30, 1e9)): 
    p = M[1]; s = p.d.snr.values; put('ALFALFA measure %g-%g' % (lo, hi), [p.slope(p.use & (s >= lo) & (s < hi))], ('ALFALFA',))
p = M[0]; s = p.d.snr.values; put('FASHI snr 15-30', [p.slope(p.use & (s < 30))], ('FASHI',))
put('FASHI snr 30 up', [p.slope(p.use & (s >= 30))], ('FASHI',))
def w20(p): t = np.maximum(p.d.W20.values, p.d.W.values)/p.d.W.values; p.e = p.e+np.log10(t); p.u_, p.s, p.b = takeout(p.X, p.k, p.g, p.e, p.cut); return p
f = Prep(Nw, 'N', a0, big); put('fresh, W50', [f.slope()], ('fresh',)); put('fresh, W20', [w20(f).slope()], ('fresh',))
log('  fresh and the FASHI and ALFALFA main numbers, weighted by 1/error^2:')
r = [R['main'][0], R['main'][1], R['fresh, W50'][0]]; w = np.array([1/x['err']**2 for x in r]); q = (w*[x['q'] for x in r]).sum()/w.sum(); log('    %+.4f +- %.4f' % (q, w.sum()**-.5)); R['with fresh'] = [q, w.sum()**-.5]
log.close(); json.dump(R, open(os.path.join(HERE, 'b_attack2_%s.json' % foot), 'w'), indent=1)

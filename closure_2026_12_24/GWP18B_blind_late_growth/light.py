"""GWP18B light of WLS1's lone galaxies, each lens with its own supply and growth. python3 -W ignore -B light.py known | read | more | corner
WLS1's reading (its Field, spread, heights, bfit, jack; repaired as in its A1) is called as it is. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json; sys.dont_write_bytecode = True; mode = sys.argv[1]
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ[v] = '1'
from model import *; H8 = HERE; LG = []
sys.path.insert(0, os.path.join(ROOT, 'closure_2026_12_23', 'GWP16_light_of_lone_galaxies')); import gwp16_lib as Q; from gwp16_lib import heights, bfit, jack, lawmass, ring, RM, NEAR, OUT, ALL, SYS, SKY, NR
def P(s=''): print(s, flush=True); LG.append(s)
def end(n): P('GWP18B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled'); open(os.path.join(H8, n + '.out'), 'w').write('\n'.join(LG) + '\n')
C17 = json.load(open(os.path.join(ROOT, 'closure_2026_12_23', 'GWP17_when_the_charge_runs_out', 'gwp17_C.json')))
F = Q.Field(reps=(('main', range(4), True),), forecasts=False); F.fore(); m = F.tm(); s = F.s
rad = (s.kind == 'radio').values; Ms = 10 ** s.lms.values; Mg = np.where(rad, 1.33 * 10 ** s.lmhi.fillna(9).values, 10 ** s.lmg.fillna(9).values)
class Sky:
    """what the sky says over the law's light, and how to read a model against it"""
    def __init__(q, ft):
        q.ft, q.M = ft, 10 ** lawmass(s, ft); B = F.sums(['law ' + ft]); g = lambda st: jack(lambda x: heights(x, m, st, bfit(x, st), 0, ALL, (NEAR, OUT)), B); q.a, _, q.c = g((0,)); n, en, _ = g((0, 1)); q.n, q.en = n[0], en[0]; q.law = q.bins(F.T['law ' + ft])
    def bins(q, T):
        """sum of weight times forecast by set (new, old lone), class, ring"""
        o = np.zeros((2, 6, NR))
        for sk in SKY: I, O, _ = F.Q['main', sk]; k = F.set[I] < 2; J = I[k]; g = F.set[J] * 6 + F.cl[J]; w = O[k, 2] * T[J]; o += np.stack([np.bincount(g, w[:, r], 12) for r in range(NR)], -1).reshape(2, 6, NR)
        return o
    def read(q, L):
        """L: rings of light of the discs with a spin (rows of F.s)"""
        t = q.bins(F.spread(L)); f = lambda st, r: (m[None] * t[list(st)])[..., slice(*r)].sum() / (m[None] * q.law[list(st)])[..., slice(*r)].sum(); sh, h = f((0,), OUT) / f((0,), NEAR), f((0, 1), NEAR); v = q.c[1, 1] - 2 * sh * q.c[0, 1] + sh * sh * q.c[0, 0]
        return dict(shape=float(sh), height=float(h), zs=float((q.a[1] - sh * q.a[0]) / np.hypot(v ** .5, SYS)), zh=float((q.n - h) / np.hypot(q.en, .12)), low=float(L[:, NEAR[0]:].min()))
if __name__ == '__main__':
    SK = {ft: Sky(ft) for ft in FT}; x = late_share(Ms, Mg); P('lenses with a spin: %d; log gas over stars less the middle at that mass: 16, 50, 84 per cent %+.2f %+.2f %+.2f; star share, middle %.2f' % (len(s), *np.percentile(x, (16, 50, 84)), np.median(Ms / (Ms + Mg))))
    for ft in FT: P('[%s] sky: far over near %.3f, near over the law %.3f +- %.3f' % (ft, SK[ft].a[1] / SK[ft].a[0], SK[ft].n, SK[ft].en))
    if mode == 'known':
        ok = []; t_ = lambda c, s_: (ok.append(bool(c)), P(('PASS ' if c else 'FAIL ') + s_))
        for ft in FT:
            G_, Me = Light(ft, ring, RM, src='gwp16', flat=True), Light(ft, ring, RM, flat=True)
            for e in (0., 2.): a = C17[ft][''][str(e)]; r = SK[ft].read(G_(SK[ft].M, Ms, Mg, e, 0.)); t_(abs(r['zs'] - a['zs']) < .1 and abs(r['zh'] - a['zh']) < .1, "(1) %s, eta %g, GWP16's runs, mean of growths: shape %.3f, height %.3f, errors %+.2f %+.2f (GWP17 %.3f, %.3f, %+.2f %+.2f)" % (ft, e, r['shape'], r['height'], r['zs'], r['zh'], a['shape'], a['height'], a['zs'], a['zh'])); r = SK[ft].read(Me(SK[ft].M, Ms, Mg, e, 0.)); P('     beside: the same with these halos: shape %.3f, height %.3f, errors %+.2f %+.2f' % (r['shape'], r['height'], r['zs'], r['zh']))
        P('KNOWN ANSWERS OF THE LIGHT: ' + ('ALL PASS' if all(ok) else '%d FAIL' % (len(ok) - sum(ok)))); end('known_light')
    if mode == 'read':
        assert 'LIGHT: ALL PASS' in open(os.path.join(H8, 'known_light.out')).read(); R = {}
        for ft in FT:
            for v, k in list(VAR.items()) + [('smooth', {})]:
                k = dict(k); mid = k.pop('mid', .7); L = Light(ft, ring, RM, **k, **(dict(smooth=True) if v == 'smooth' else {})); R[ft + '|' + v] = {'%g,%g' % (e, l): SK[ft].read(L(SK[ft].M, Ms, Mg, e, l, mid)) for e in ETA for l in LAM}
            for n, a in (('shape', 'zs'), ('height', 'zh')):
                P('[%s] light, %s: errors from the sky; rows eta, columns lam %s' % (ft, n, ' '.join('%g' % l for l in LAM)))
                for e in ETA: q = [R[ft + '|']['%g,%g' % (e, l)] for l in LAM]; P('   eta %-4g %s | %s' % (e, ' '.join('%+.2f' % y[a] for y in q), ' '.join('%.3f' % y[n] for y in q)))
        json.dump(R, open(os.path.join(H8, 'read_C.json'), 'w'), indent=0); end('read_C')
    if mode == 'more':
        R = json.load(open(os.path.join(EXT, 'more_AB.json')))
        for ft in FT:
            for k, o in (('smooth curves between the runs', dict(smooth=True)), ("GWP16's own runs, growth held in 0.5 to 1", dict(src='gwp16')), ('every halo again with a second seed', dict(src='own2'))): L = Light(ft, ring, RM, **o); q = [[SK[ft].read(L(SK[ft].M, Ms, Mg, e, l)) for l in LAM] for e in ETA]; R[ft + '|' + k] += [[[x[n] for x in y] for y in q] for n in ('zs', 'zh')]
        json.dump(R, open(os.path.join(H8, 'read_more.json'), 'w'))
    if mode == 'corner':
        L = {ft: Light(ft, ring, RM) for ft in FT}; R = []
        for ft, e, l, mid, za, zb in json.load(open(os.path.join(EXT, 'corner_AB.json'))): r = SK[ft].read(L[ft](SK[ft].M, Ms, Mg, e, l, mid)); R.append([ft, e, l, mid, za, zb, r['zs'], r['zh']])
        json.dump(R, open(os.path.join(H8, 'read_corner.json'), 'w'), indent=0)

"""THE READING.  usage: s_read.py main | rows1 | rows2"""
from s_lib import *
part = sys.argv[1]; T = clusters(); S = members(T, os.environ.get('OCL1B_CACHE')); _m = {}
def data(ks=1.1, comp='u', rad=None, nmin=20, **kw):
    ids, sel = choose(T, S, nmin=nmin, **kw); us, es, keep = [], [], []
    for i, x in zip(ids, sel):
        o = across(S, x, T['dist50'][i]); g = np.ones(len(x), bool)
        if rad == 'in': g = o['R'] <= np.median(o['R'])
        if rad == 'out': g = o['R'] > np.median(o['R'])
        us.append(o[comp][g]); es.append(ks*o['e'+comp][g])
    return ids, us, es
def go(nm, ks=1.1, fm=1., fr=1., kind='king', recipe='raghavan', fixf=None, nboot=200, show=True, **kw):
    ids, us, es = data(ks=ks, **kw); sp = speeds(T, ids, fm, fr, kind); r = fitA(us, es, sp, recipe=recipe, fixf=fixf, nboot=nboot); r.update(ids=ids, us=us, es=es, sp=sp)
    if show:
        s = shape(us, es, r['w'], 60)
        print('%-36s clusters %3d stars %5d  A can %.3f +- %.3f  alt %.3f +- %.3f  doubles %.2f scatter %.2f width %.3f shape %.2f +- %.2f' % (nm, len(ids), sum(map(len, us)), r['canonical']['A'], r['canonical']['e'], r['alt']['A'], r['alt']['e'], r['canonical']['f'], r['canonical']['tau'], np.median(r['w']), *s), flush=True)
    return r
if part == 'main':
    b = go('MAIN small clusters', nboot=400); P = {}
    var = dict(mass=[dict(fm=10**-.1), dict(fm=10**.1)], size=[dict(fr=10**-.1), dict(fr=10**.1)], errors=[dict(ks=1.), dict(ks=1.3)], doubles=[dict(recipe='dm'), dict(recipe='opik')], layout=[dict(kind='plummer'), dict(kind='hernquist')])
    for k, v in var.items(): P[k] = [go('  '+k+' '+str(list(x.values())[0]), nboot=0, **x) for x in v]
    sh = shape(b['us'], b['es'], b['w'], 400); n = len(b['ids'])
    for ft in ('canonical', 'alt'):
        c = b[ft]; pp = {k: max(abs(x[ft]['A']-c['A']) for x in v) for k, v in P.items()}; e = np.sqrt(c['e']**2+sum(x*x for x in pp.values())); A = c['A']
        w1 = 'RULED OUT' if A < .95-3*e and sh[0]-3*sh[1] > 2.3 else 'FOLLOW THE LAW' if abs(A-.95) < 2*e or A > .85 else 'CANNOT TELL'
        w3 = 'NOTHING EXTRA SEEN' if abs(A) < 2*e else 'SOMETHING EXTRA, OF ORDINARY SIZE' if 0 < A < .5 else 'CANNOT TELL'
        print('%s: A %.3f, drawn again %.3f, %s, TOTAL e %.3f; %.1f e below 0.95; shape %.3f +- %.3f; word 1 %s; word 3 %s' % (ft, A, c['e'], ' '.join('%s %.3f' % z for z in pp.items()), e, (.95-A)/e, *sh, w1, w3))
        L = b['L']; ll = np.log10(b['sp'][ft]); at = np.array([np.interp(q, LS, y) for q, y in zip(ll, L)]); d = 2*(L.max(1)-at)
        print('  each cluster 3 errors too slow for the law: %d of %d; 3 errors too fast: %d; below the law at all: %d' % (np.sum((d > 9) & (np.log10(b['w']) < ll)), n, np.sum((d > 9) & (np.log10(b['w']) > ll)), np.sum(np.log10(b['w']) < ll)))
        dn = 2*(L.max(1)-np.array([np.interp(q, LS, y) for q, y in zip(np.log10(b['sp']['newton']), L)])); print('  3 errors above Newton: %d' % np.sum((dn > 9) & (b['w'] > b['sp']['newton'])))
        r = 10**np.median(np.log10(b['w']/b['sp'][ft])); print('  middle of width/law %.3f, so the mass must be %.3f of the listed one for the law; width/Newton %.2f' % (r, r**4, np.median(b['w']/b['sp']['newton'])))
    # slopes with mass and size
    from scipy.optimize import minimize
    lm, lr, L = np.log10(T['MassJ'][b['ids']]), np.log10(T['r50Jpc'][b['ids']]), b['L']; X = np.stack([np.ones(n), lm-lm.mean(), lr-lr.mean()], 1)
    def nll(p, w):
        q = (X@p[:3])[:, None]+np.exp(p[3])*_x; y = np.array([np.interp(a, LS, z) for a, z in zip(q, L)]); top = y.max(1); return -np.sum(w*(top+np.log((np.exp(y-top[:, None])*_w).sum(1))))
    from s_lib import _x, _w
    f = lambda w: minimize(nll, [-.5, .3, 0, -2], args=(w,), method='Nelder-Mead', options=dict(maxiter=500, fatol=.01, xatol=.002)).x
    p = f(np.ones(n)); rg = np.random.default_rng(4); bs = np.array([f(np.bincount(rg.integers(0, n, n), minlength=n)) for _ in range(25)])
    print('slope of width with mass %.3f +- %.3f (law 0.25, Newton 0.50), with size %.3f +- %.3f (0, -0.50)' % (p[1], bs[:, 1].std(), p[2], bs[:, 2].std()))
    # the claim's own table
    t = (T['Type'] == 'o') & (T['dist50'] < 3000) & (abs(T['Z']) < 150) & (T['N'] <= 250) & (T['MassJ'] > 0) & (T['r50Jpc'] > 0) & (T['s_pmRA'] > 0) & (T['s_pmDE'] > 0)
    v = K*T['dist50']/1000*np.sqrt((T['s_pmRA']**2+T['s_pmDE']**2)/2); X = np.stack([np.ones(t.sum()), np.log10(T['dist50'][t]), np.log10(T['MassJ'][t]), np.log10(T['r50Jpc'][t])], 1); y = np.log10(v[t])
    p = np.linalg.lstsq(X, y, rcond=None)[0]; bs = []
    for _ in range(300): i = rg.integers(0, len(y), len(y)); bs.append(np.linalg.lstsq(X[i], y[i], rcond=None)[0])
    print('TABLE: %d clusters, slope of log speed with log distance %.3f +- %.3f, mass %.3f +- %.3f, size %.3f +- %.3f' % (t.sum(), *sum([[p[i], np.std(bs, 0)[i]] for i in (1, 2, 3)], [])))
    it = np.where(t)[0]; law = speeds(T, it)['canonical']
    for lo, hi in ((0, 500), (500, 1000), (1000, 1500), (1500, 2000), (2000, 2500), (2500, 3000)):
        g = (T['dist50'][it] >= lo) & (T['dist50'][it] < hi); print('  %d-%d pc: %d clusters, table speed %.3f, law %.3f, middle ratio %.2f' % (lo, hi, g.sum(), np.median(v[it][g]), np.median(law[g]), np.median(v[it][g]/law[g])))
    print('  table speed / my width in the same %d small clusters: middle %.2f' % (n, np.median(v[b['ids']]/b['w'])))
if part == 'rows1':
    z = lambda c: dict(cl=c); d = T['dist50']; age = T['logAge50']
    go('all clusters *', small=None); go('more than 250 stars', small='big'); go('older than 100 Myr *', **z(age > 8)); go('younger than 30 Myr', **z(age < np.log10(3e7)))
    go('nearer than 500 pc *', **z(d < 500)); go('beyond 500 pc *', **z(d >= 500)); go('quarter of the mass *', fm=.25); go('half the mass', fm=.5); go('no doubles', fixf=0.); go('along the motion', comp='v')
    i, _ = choose(T, S); go('compact half', **z(T['r50Jpc'] < np.median(T['r50Jpc'][i])))
if part == 'rows2':
    z = lambda c: dict(extra=c); g = S['Gmag']
    go('membership above 0.5 *', **z(S['Prob'] > .5)); go('membership above 0.8', **z(S['Prob'] > .8)); go('errors below 0.1 *', ecut=.1); go('errors up to 0.25', ecut=.25); go('RUWE below 1.15', ruwe=1.15)
    go('brighter than G 14', **z(g < 14)); go('fainter than G 14 *', **z(g >= 14)); go('inner half', rad='in'); go('outer half', rad='out'); go('membership below 0.5, 10 stars up', nmin=10, **z(S['Prob'] <= .5))
    ids, _ = choose(T, S); q = np.isin(np.arange(len(T['N'])), ids[T['MassJ'][ids]/T['NJ'][ids] < np.median(T['MassJ'][ids]/T['NJ'][ids])]); go('better-seen half (mass per star low)', cl=q)
if part == 'los':
    for cut, nmin, small in ((1., 10, None), (.5, 8, None), (.7, 8, None), (1.5, 8, True)):
        ids, sel = choose(T, S, small, nmin=nmin, ecut=9, extra=np.isfinite(S['RV']) & (S['e_RV'] < cut)); ua, ea, ws, ew = [], [], [], []
        i2, s2 = choose(T, S, None, nmin=5); m = dict(zip(i2, s2)); idk = []
        for i, x in zip(ids, sel):
            if i not in m: continue
            o = across(S, m[i], T['dist50'][i]); n, _, _ = basis(S['RA_ICRS'][x], S['DE_ICRS'][x])
            c = basis(S['RA_ICRS'][m[i]], S['DE_ICRS'][m[i]])[0].mean(0); c /= np.linalg.norm(c); r0 = np.degrees(np.arctan2(c[1], c[0])); d0 = np.degrees(np.arcsin(c[2])); _, a0, dd = basis(np.array(r0), np.array(d0)); V = o['V'][0]*a0+o['V'][1]*dd+o['V'][2]*c
            ws.append(S['RV'][x]-n@V); ew.append(S['e_RV'][x]); ua.append(o['u']); ea.append(1.1*o['eu']); idk.append(i)
        sp = speeds(T, np.array(idk)); a = fitA(ua, ea, sp); l = fitA(ws, ew, sp, los=True); l0 = fitA(ws, ew, sp, los=True, fixf=0.); l5 = fitA(ws, ew, sp, los=True, recipe='dm', fixf=.3)
        print('LINE OF SIGHT e_RV<%.1f n>=%d %s: %d clusters %d stars' % (cut, nmin, 'small' if small else 'all', len(idk), sum(map(len, ws))), end='')
        for ft in ('canonical', 'alt'): print(' | %s: along %.2f +- %.2f, across %.2f +- %.2f, gap %.1f errors' % (ft, l[ft]['A'], l[ft]['e'], a[ft]['A'], a[ft]['e'], (l[ft]['A']-a[ft]['A'])/np.hypot(l[ft]['e'], a[ft]['e'])), end='')
        print(' | doubles share %.2f; no doubles %.2f, 0.3 other recipe %.2f; middle width along %.2f across %.2f law %.2f' % (l['canonical']['f'], l0['canonical']['A'], l5['canonical']['A'], np.median(l['w']), np.median(a['w']), np.median(sp['canonical'])), flush=True)

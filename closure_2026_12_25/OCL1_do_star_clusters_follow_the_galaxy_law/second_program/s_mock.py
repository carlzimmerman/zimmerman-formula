"""Made-up clusters on the real places, errors, masses, sizes; made-up bulk motion; the whole chain run on them.
No real motion or RV is used (both are overwritten).  usage: s_mock.py seed"""
from s_lib import *
seed = int(sys.argv[1]) if __name__ == "__main__" else 0; T = clusters(); S = members(T, os.environ.get('OCL1B_CACHE'))
for k in ('pmRA', 'pmDE'): S[k] = np.zeros(len(S['cid']))
S['RV'] = np.where(np.isfinite(S['RV']), 0., np.nan)
ids, sel = choose(T, S); sp = speeds(T, ids); sP = speeds(T, ids, kind='plummer')
def prof(M, R, a0):
    x, dm, m, l = shape_tab('plummer', 0); gn = G*M*m/(x*R)**2; g = gn/2+np.sqrt(gn**2/4+gn*a0); rho = dm/x**3
    I = np.concatenate([np.cumsum((.5*(rho*g*x)[1:]+.5*(rho*g*x)[:-1])[::-1]*np.diff(l)[::-1])[::-1], [0]])*R/rho
    return x, np.sqrt(np.maximum(I, 0))
def make(rng, truth, recipe='opik', fd=.4, extra=0., trim=None, ks=1.1, scat=.05, expand=0., soft=False):
    us, es, evs = [], [], []; sg = []
    for i, x in zip(ids, sel):
        n = len(x); d = T['dist50'][i]; M, R = T['MassJ'][i], T['r50Jpc'][i]; nn, ea, ed = basis(S['RA_ICRS'][x], S['DE_ICRS'][x]); n0 = nn.mean(0); n0 /= np.linalg.norm(n0)
        b = d*np.arccos(np.clip(nn@n0, -1, 1))/R; tt = rng.uniform(-1, 1, n); z = np.sqrt(1+b*b)*tt/np.sqrt(1.0001-tt**2)  # near Plummer along the sight line
        z = np.clip(z, -4, 4)
        xx, sr = prof(M, R, 0 if truth == 'newton' else A0['canonical'])
        s = np.interp(np.sqrt(b*b+z*z), xx, sr)*10**rng.normal(0, scat); s = np.hypot(s, extra); sg.append(s.mean())
        V = np.array([-5., 12., -3.])+rng.normal(0, 12, 3); pec = rng.normal(0, 1, (n, 3))*s[:, None]
        pos = nn*(d+z*R)[:, None]-n0*d; pec = pec+expand*pos
        vv = V+pec; m = np.where(np.isfinite(S['Mass50'][x]), S['Mass50'][x], .7); isd = rng.uniform(size=n) < fd; dv = np.zeros((n, 2)); todo = np.where(isd)[0]
        for _ in range(20):                       # doubles seen as such by RUWE are drawn again: the real list has none
            if not len(todo): break
            v, k = doubles(len(todo), rng, recipe, m[todo], d, S['Gmag'][x][todo]); dv[todo[k]] = v[k]; todo = todo[~k]
        di = d+z*R; f = K*di/1000; e1, e2, c = S['e_pmRA'][x], S['e_pmDE'][x], S['pmRApmDECor'][x]; q1 = rng.normal(size=n); q2 = c*q1+np.sqrt(1-c*c)*rng.normal(size=n)
        t1 = (pec*ea).sum(1)+dv[:, 0]; t2 = (pec*ed).sum(1)+dv[:, 1]
        pm = np.array([((vv*ea).sum(1)+dv[:, 0])/f+ks*e1*q1, ((vv*ed).sum(1)+dv[:, 1])/f+ks*e2*q2])
        rv = np.where(np.isfinite(S['RV'][x]), (vv*nn).sum(1)+rng.normal(size=n)*np.nan_to_num(S['e_RV'][x], nan=1)+rng.normal(0, 4, n)*(rng.uniform(size=n) < .3), np.nan)
        y = x
        if trim:
            f0 = K*d/1000; o1, o2 = t1+ks*e1*q1*f0, t2+ks*e2*q2*f0; w = np.sqrt(np.mean(s)**2+np.median((ks*f0)**2*(e1**2+e2**2)/2)); rad = np.hypot(o1-np.median(o1), o2-np.median(o2))/w; k = rad < trim if not soft else rng.uniform(size=n) < np.exp(-.5*(rad/trim)**2)
            if k.sum() < 12: k[:] = True
            y, pm, rv = x[k], pm[:, k], rv[k]
        o = across(S, y, d, pm, rv); us.append(o['u']); es.append(1.1*o['eu'])
    return us, es, np.array(sg)
ALT = len(sys.argv) > 2
runs = [('law', dict(truth='law')), ('law, doubles 0.2 raghavan', dict(truth='law', recipe='raghavan', fd=.2)), ('law, true errors as quoted', dict(truth='law', ks=1.)),
 ('newton', dict(truth='newton')), ('newton, true errors as quoted', dict(truth='newton', ks=1.)), ('newton + 0.2 km/s', dict(truth='newton', extra=.2)), ('newton, expanding 0.05 km/s/pc', dict(truth='newton', expand=.05)),
 ('law, cut at 2.5 spreads', dict(truth='law', trim=2.5)), ('law, cut at 2.0', dict(truth='law', trim=2.)), ('law, cut at 1.5', dict(truth='law', trim=1.5)), ('law, cut at 1.2', dict(truth='law', trim=1.2)), ('law, cut at 1.0', dict(truth='law', trim=1.))]
if ALT: runs = [('law, SOFT cut 1.5', dict(truth='law', trim=1.5, soft=True)), ('law, SOFT cut 1.0', dict(truth='law', trim=1., soft=True)), ('law, SOFT cut 0.7', dict(truth='law', trim=.7, soft=True)),
 ('law, dm doubles 0.55', dict(truth='law', recipe='dm', fd=.55)), ('newton, dm doubles 0.55', dict(truth='newton', recipe='dm', fd=.55)), ('newton + 0.2, dm 0.55', dict(truth='newton', extra=.2, recipe='dm', fd=.55)), ('law, own scatter 0.15 dex', dict(truth='law', scat=.15))]
for j, (nm, kw) in enumerate(runs if __name__ == "__main__" else []):
    rng = np.random.default_rng(100*seed+j); us, es, sg = make(rng, **kw); r = fitA(us, es, sp, foot=('canonical',), nboot=100); c = r['canonical']; sh = shape(us, es, r['w'], 60)
    print('%-32s seed %d A %.3f +- %.3f scatter %.2f doubles %.2f shape %.2f +- %.2f middle width %.3f (put in %.3f) stars %d' % (nm, seed, c['A'], c['e'], c['tau'], c['f'], *sh, np.median(r['w']), np.median(sg), sum(map(len, us))), flush=True)

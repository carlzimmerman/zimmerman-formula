"""Quick checks of the engine, made-up skies only."""
from common import *
import sky, time
p = sky.load(); p = sky.sub(p, p['main']); rng = np.random.default_rng(5); n = len(p['sep'])
q = dict(p); q['splx'] = p['splx']*0; q['cov'] = p['cov']*1e-8; q['common'] = p['common']*0
q['hasrv'] = p['hasrv'] | True; q['plxraw'] = p['plxraw']*50
th = {'alpha': np.ones(4), 'x': np.full(3, 1.6)}

def med(shape, q=q, b=0, hid=False, k=300):
    o = sky.orbits(q, k, shape, rng); h = np.ones(o['s'].shape, bool) if hid else None
    x, c, W = sky.observe(q, o, 'canonical', [b], rng, h)[0]
    i = np.argsort(x.ravel()); cw = np.cumsum(W.ravel()[i])
    return x.ravel()[i][np.searchsorted(cw, cw[-1]/2)], (c*W).sum()/W.sum()
print('thermal orbits, no errors: middle x %.4f, mean cos 2 psi %.4f (must be 0)' % med(th))
print('shapes and sizes of WBM8:  middle x %.4f, mean cos 2 psi %.4f' % med(sky.OUR))
print('with errors:               middle x %.4f, mean cos 2 psi %.4f' % med(sky.OUR, p))
print('with errors, all a further star:    %.4f, %.4f' % med(sky.OUR, p, hid=True))
print('with errors, the law:               %.4f, %.4f' % med(sky.OUR, p, b=1))
# the same by plain drawing: sizes a^-1.6, even in time, any view; separations 5 to 6
m = 4000000; a = rng.uniform(60**-.6, 1, m)**(-1/.6); e = .99*np.sqrt(rng.random(m)); E = sky.kepler(rng.random(m)*2*np.pi, e, 40)
P, Q = sky.view((m,), rng); w = 1 - e*np.cos(E); b = np.sqrt(1 - e*e)
pos = ((np.cos(E) - e)*P + b*np.sin(E)*Q)[:2]*a; v = ((-np.sin(E)*P + b*np.cos(E)*Q)/w)[:2]/np.sqrt(a)
s = np.hypot(pos[0], pos[1]); k = (s > 5) & (s < 6)
print('plain drawing, thermal:    middle x %.4f' % np.median(np.hypot(v[0], v[1])[k]*np.sqrt(s[k])))
t = time.time(); H = sky.table(sky.sub(p, np.arange(0, n, 10)), sky.OUR, 1, k=200)
print('table, a tenth of the pairs, 200 orbits: %.1f s' % (time.time() - t), H.shape)
t = time.time(); sky.pick(p, sky.OUR, 'canonical', 0, .12, rng); print('one sky %.1f s' % (time.time() - t))

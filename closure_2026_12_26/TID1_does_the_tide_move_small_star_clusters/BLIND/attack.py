"""attacks on the reading; written before the real sky was opened"""
from core import *
cl, _, m = places(); z = np.load(EXT+'/real.npz'); A, H = loadask(cl, 'all'); f = cosang(cl)
o = np.where(cl.main.values)[0]; cm = cl.iloc[o].reset_index(drop=True); Y, C = z['base_Y'][o], z['base_C'][o]; A, H, f = A[o], H[o], f[o]
l, b = rad(cm.l.values), rad(cm.b.values)
def fit(Y, C, A, H, extra=None, B=200):
    n = len(Y); X = np.stack([A[:, [0, 3]], H[:, [0, 3]], np.ones((n, 2))], -1)
    if extra is not None: X = np.concatenate([X, extra], -1)
    y, cc = Y[:, [0, 3]], C[np.ix_(range(n), [0, 3], [0, 3])]; c, _, _, t = together(y, cc, X)
    return c, boot(lambda i: together(y[i], cc[i], X[i], tau=t)[0], n, B).std(0)
def say(name, r): print('%-62s F %+.2f +- %.2f  H %+.2f +- %.2f  others %s' % (name, r[0][0], r[1][0], r[0][1], r[1][1], ' '.join('%+.1f+-%.1f' % q for q in zip(r[0][2:], r[1][2:]))), flush=True)
pair = lambda a, b: np.stack([a, b], -1)[..., None]
say('as read', fit(Y, C, A, H)); on = np.ones(len(o)); no = 0*on
say('l slopes and b slopes each with a growth of their own', fit(Y, C, A, H, pair(on, no)))
print('-- Gaia errors that go with place')
obl = rad(23.4393)
ep = np.array([0, -np.sin(obl), np.cos(obl)])
ra, de = rad(cm.ra.values), rad(cm.dec.values)
ea = np.stack([-np.sin(ra), np.cos(ra), no], -1); ed = np.stack([-np.sin(de)*np.cos(ra), -np.sin(de)*np.sin(ra), np.cos(de)], -1)
c1, c2 = pm_angle(cm.ra.values, cm.dec.values, cm.b.values); elq = c1[:, None]*ea+c2[:, None]*ed; ebq = -c2[:, None]*ea+c1[:, None]*ed
th = np.arctan2(elq@ep, ebq@ep)          # angle between the b direction and the ecliptic pole
D = cm.distance_50.values/1e3; b_ecl = np.abs(np.einsum('nk,k->n', np.stack([np.cos(de)*np.cos(ra), np.cos(de)*np.sin(ra), np.sin(de)], -1), ep))
say('+ stretch along and across the ecliptic, free', fit(Y, C, A, H, np.concatenate([pair(np.cos(2*th), -np.cos(2*th)), pair(np.sin(2*th), -np.sin(2*th))], -1)))
say('+ the same, growing with distance', fit(Y, C, A, H, np.concatenate([pair(np.cos(2*th)*D, -np.cos(2*th)*D), pair(np.sin(2*th)*D, -np.sin(2*th)*D)], -1)))
print('-- strays from the disc: they shear, sin 2l in the l slope, reflex of the Sun')
say('+ sin 2l and a term with own motion along l', fit(Y, C, A, H, pair(np.sin(2*l)*np.cos(b)**2, no)))
print('-- parts of the sky left out')
for k in range(8):
    w = (np.degrees(l) % 360)//45 != k; say('without l %d to %d (%d clusters left)' % (45*k, 45*k+45, w.sum()), fit(Y[w], C[w], A[w], H[w], B=100))
print('-- wrong line-of-sight speed: the stars again with it changed')
pm = pd.read_parquet(os.path.join(EXT, '../ocl3/members.parquet'), columns=['id', 'source_id', 'pmra', 'pmdec']); m = m[m.id.isin(cm.id)].merge(pm, on=['id', 'source_id'])
m['ml'], m['mb'] = pm_to_lb(m.ra.values, m.dec.values, m.b.values, m.pmra.values, m.pmdec.values); g = {i: q for i, q in m.groupby('id')}
rng = np.random.default_rng(4); cut = {}
for name, dv, clip in (('all +5 km/s', lambda c: 5., 0), ('all 0 (speed not used)', lambda c: -c.radial_velocity, 0), ('scattered by 5 km/s', lambda c: 5*rng.normal(), 0), ('stars beyond 0.6 km/s of the middle cut', lambda c: 0., .6), ('stars beyond 1 km/s cut', lambda c: 0., 1.)):
    y, cc = np.zeros((len(cm), 4)), np.zeros((len(cm), 4, 4)); ok = np.ones(len(cm), bool)
    for i, c in enumerate(cm.itertuples()):
        q = g[c.id]; s, v = tolocal(q.l.values, q.b.values, q.ml.values, q.mb.values, c.l, c.b, c.distance_50, own(c, c.radial_velocity+dv(c))); e = q[['el', 'eb']].values*KAP*c.distance_50/1e3
        if clip:
            k = np.hypot(*(v-np.median(v, 0)).T) < clip; s, v, e = s[k], v[k], e[k]
        if len(s) < 12: ok[i] = False; continue
        y[i], cc[i], _ = slope(s, v, e)
    say(name, fit(y[ok], cc[ok], A[ok], H[ok], B=100))
print('-- made-up round clusters with 15 stars in 100 from the shearing disc behind and before them, taken inside a round window of 1.5 km/s')
for sd in (1, 2):
    rng = np.random.default_rng(sd); y, cc = np.zeros((len(cm), 4)), np.zeros((len(cm), 4, 4))
    for i, c in enumerate(cm.itertuples()):
        q = g[c.id]; n = len(q); D_ = c.distance_50; rc, el, eb = basis(c.l, c.b); R = axes(c.l, c.b, D_/1e3); rJ = c.rJpc; e = q[['el', 'eb']].values*KAP*D_/1e3
        s = rng.normal(size=(n, 2)); s *= (c.r50Jpc*np.sqrt(rng.random(n)/rng.random(n)).clip(0, rJ/c.r50Jpc)/np.linalg.norm(s, axis=1))[:, None]; v = .3*rng.normal(size=(n, 2))
        fz = np.where(rng.random(n) < .15)[0]; S = np.zeros((3, 3)); S[1, 0] = -(27.2-2*15.3)*-1; S[0, 1] = -27.2; S = R.T@S@R/1e3; V = own(c)
        for j in fz:
            while True:
                a = 2*np.pi*rng.random(); r = rJ*np.sqrt(rng.random()); p = np.array([r*np.cos(a), r*np.sin(a)]); dz = 150*rng.normal()
                u = S@(el*p[0]+eb*p[1]+rc*dz)+R.T@(rng.normal(size=3)*[25, 15, 12]); w = np.array([u@el-V@el*dz/D_, u@eb-V@eb*dz/D_])
                if np.hypot(*w) < 1.5: break
            s[j], v[j] = p, w
        y[i], cc[i], _ = slope(s, v+e*rng.normal(size=(n, 2)), e)
    say('  sky %d' % sd, fit(y, cc, A, H, B=100))

"""the reading, frozen before the real sky was opened"""
from core import *
cl, _, _ = places(); z = np.load(EXT+'/real.npz'); assert (z['id'] == cl.id.values).all()
A, H = loadask(cl, 'all'); f = cosang(cl); Y, C = z['base_Y'], z['base_C']; m = cl.main.values
age = 10**(cl.logAge50.values-6); D = cl.distance_50.values; M = cl.MassJ.values; size = (cl.r50Jpc/cl.rJpc).values
def rd(o, Y=Y, C=C, A=A, H=H, use=(0, 3), B=200):
    o = np.where(o & np.isfinite(Y[:, 0]) & np.isfinite(A[:, 0]))[0]
    c, V, w, t = FH(Y[o], C[o], A[o], H[o], use=use)
    b = boot(lambda i: FH(Y[o][i], C[o][i], A[o][i], H[o][i], use=use, tau=t)[0], len(o), B)
    return c, b.std(0), t, len(o), b
o = np.where(m)[0]; c, d, t, n, b = rd(m, B=400); F, dF = c[0], d[0]
print('MAIN %d clusters: F %+.3f +- %.3f (d)  H %+.3f +- %.3f  growth %+.2f +- %.2f km/s/kpc; scatter between clusters %.1f, own growth %.1f' % (n, c[0], d[0], c[1], d[1], c[2], d[2], *np.sqrt(t)))
print('F over d: %.1f; share of redraws at or below 0: %.4f' % (F/dF, (b[:, 0] <= 0).mean()))
rng = np.random.default_rng(3); S = []
for k in range(400):
    p = rng.permutation(len(o)); S.append(FH(Y[o], C[o], A[o][p], H[o][p], tau=t)[0][0])
S = np.array(S); print('400 reshuffled skies: mean %+.3f, scatter %.3f, highest %+.3f, lowest %+.3f, above the real one %d' % (S.mean(), S.std(), S.max(), S.min(), (S >= F).sum()))
p, Vp, _, tp = PQ(Y[o], C[o], H[o], f[o]); q = PQ(A[o]+H[o], C[o], H[o], f[o], tau=tp)[0]
bb = boot(lambda i: PQ(Y[o][i], C[o][i], H[o][i], f[o][i], tau=tp)[0], len(o), 400)
an = ang(p[2], p[3]); e1 = np.degrees(np.hypot(p[2]*bb[:, 3].std(), p[3]*bb[:, 2].std())/(p[2]**2+p[3]**2)/2); aa = ang(bb[:, 2], bb[:, 3]); e2 = np.percentile(np.abs((aa-an+90) % 180-90), 68)
print('AXIS: P %+.2f +- %.2f  Q %+.2f +- %.2f -> %+.1f +- %.1f deg (68%% of redraws within %.1f); asked P %.2f Q %.2f -> %+.1f deg; H there %+.2f growth %+.2f' % (p[2], bb[:, 2].std(), p[3], bb[:, 3].std(), an, e1, e2, q[2], q[3], ang(q[2], q[3]), p[1], p[0]))
da = abs((an-ang(q[2], q[3])+90) % 180-90); axok = da <= 3*e1
var = {}
for tag in ('size+', 'size-', 'mass+', 'mass-', 'slow', 'fast', 'nospin', 'corot', 'draw2', 'allstars', 'shallow'):
    a2, h2 = loadask(cl, tag); var[tag] = FH(Y[o], C[o], a2[o], h2[o], tau=t)[0][:2]
    print('  asked with %-8s F %+.3f H %+.3f' % (tag, *var[tag]))
g = lambda a, b: (var[a][0]-var[b][0])/2
e = np.sqrt(dF**2+g('size+', 'size-')**2+g('mass+', 'mass-')**2+g('slow', 'fast')**2+g('nospin', 'corot')**2+(var['draw2'][0]-F)**2/2); print('total error e %.3f' % e)
seen = F >= 4*dF and F > S.max() and axok
w1 = ('SEEN, AT NEWTON\'S STRENGTH' if .55 <= F <= 1.45 else 'SEEN') if seen else ('NOT SEEN' if F <= 2*dF and .9-F >= 4*dF else 'CANNOT TELL')
w2 = 'RULED OUT BY THE STREAM' if seen and F >= .55 else ('HOLDS UP HERE, NEWTON DOES NOT' if w1 == 'NOT SEEN' else 'CANNOT TELL')
print('WORD 1:', w1, '\nWORD 2:', w2)
top = np.sort(M[m])[-20]
rows = [('up to 250 stars*', m & (cl.NJ.values <= 250)), ('over 250 stars*', m & (cl.NJ.values > 250)), ('nearer than 1.2 kpc*', m & (D < 1200)), ('beyond 1.2 kpc*', m & (D >= 1200)),
        ('size under 0.33*', m & (size < .33)), ('size over 0.33*', m & (size >= .33)), ('over 250 Myr*', m & (age > 250)), ('l less b slope only*', m, 'diff'), ('l slopes only*', m, 'l'), ('b slopes only', m, 'b'),
        ('without 20 weightiest*', m & (M < top)), ('errors below 0.10*', m, 'err10'), ('RUWE below 1.15*', m, 'ruwe115'), ('membership over one half*', m, 'prob5'), ('one strength for both', m, 'one'), ('cross slopes only', m, 'cross'),
        ('30 to 100 Myr', (age >= 30) & (age < 100) & (D < 2000)), ('under 30 Myr', (age < 30) & (D < 2000)), ('2 to 3 kpc', (age > 100) & (D >= 2000)), ('line-of-sight speed from 10+ stars', m & (cl.radial_velocity_n_stars.values >= 10)), ('inside 0.7 tidal radii', m, 'in07'),
        ('mass up to 250 suns', m & (M <= 250)), ('mass over 250 suns', m & (M > 250)), ('l toward or away (|sin l|<0.5)', m & (abs(np.sin(rad(cl.l.values))) < .5)), ('l sideways (|sin l|>0.5)', m & (abs(np.sin(rad(cl.l.values))) >= .5)),
        ('bright half of the stars', m, 'bright'), ('faint half of the stars', m, 'faint'), ('northern sky (dec>0)', m & (cl.dec.values > 0)), ('southern sky', m & (cl.dec.values <= 0))]
frag = []
for r in rows:
    k = r[2] if len(r) > 2 else ''
    if k in ('err10', 'ruwe115', 'prob5', 'in07', 'bright', 'faint'): c, d, _, n, _ = rd(r[1], z[k+'_Y'], z[k+'_C'])
    elif k == 'cross': c, d, _, n, _ = rd(m, use=(1, 2))
    elif k == 'l': c, d, _, n, _ = rd(m, use=(0,))
    elif k == 'b': c, d, _, n, _ = rd(m, use=(3,))
    elif k in ('diff', 'one'):
        if k == 'diff':
            y = (Y[o, 0]-Y[o, 3])[:, None]; cc = (C[o, 0, 0]+C[o, 3, 3]-2*C[o, 0, 3])[:, None, None]; X = np.stack([A[o, 0]-A[o, 3], H[o, 0]-H[o, 3]], -1)[:, None]
        else: y = Y[o][:, [0, 3]]; cc = C[np.ix_(o, [0, 3], [0, 3])]; X = np.stack([(A+H)[o][:, [0, 3]], np.ones((len(o), 2))], -1)
        c, _, _, tt = together(y, cc, X); d = boot(lambda i: together(y[i], cc[i], X[i], tau=tt)[0], len(o), 200).std(0); n = len(o)
        if k == 'one': c, d = [c[0], np.nan, c[1]], [d[0], np.nan, d[1]]
        else: c, d = [*c, np.nan], [*d, np.nan]
    else: c, d, _, n, _ = rd(r[1])
    bad = '*' in r[0] and ((seen and c[0] < 2*d[0]) or abs(c[0]-F) > 3*d[0])
    if bad: frag.append(r[0])
    print('| %s | %d | %+.2f +- %.2f | %+.2f +- %.2f | %+.1f +- %.1f |%s' % (r[0], n, c[0], d[0], c[1], d[1], c[2], d[2], ' <- FRAGILE' if bad else ''))
print('FRAGILE' if frag else 'NOT FRAGILE', frag, '(row "read before by OCL1" done apart if a list is at hand)')

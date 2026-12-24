"""Part A, directions: the real pairs. Run after a_plant.py is done and WAYS.md is written."""
from dirs2 import *
v, ps = setup()
cf = align((ps, v))
tab = Table(fit_speed_law(v))
nw = newton_speeds()
rng = np.random.default_rng(3)
tabN = Table(fit_speed_law(np.concatenate([rng.choice(nw['wide'], 20000), rng.choice(nw['close'], 20000)])))
D = {}
for L in ('N', 'cN'):
    P = load(L)
    P = cut(P, P['strong'])
    e, n, de, dn = relmotion(P)
    off = (de - e, dn - n)
    P['red'] = np.nanmax(np.stack([P['bp_rp1'], P['bp_rp2']]), 0)
    P['Gf'] = np.maximum(P['phot_g_mean_mag1'], P['phot_g_mean_mag2'])
    P['Gb'] = np.minimum(P['phot_g_mean_mag1'], P['phot_g_mean_mag2'])
    P['rmax'] = np.maximum(P['ruwe1'], P['ruwe2'])
    P['qe'] = P['sb'] / P['sa']
    P['x'] = np.cos(2 * (P['ax'] - P['pa_en']))
    LL = curve(P, e, n, off, tab, cf)
    X = {'null': curve(P, e, n, off, tab, cf, turn=np.pi / 4), 'newton': curve(P, e, n, off, tabN, cf),
         'correlation in cut': curve(P, e, n, off, tab, cf, corr=True), 'no lining up': curve(P, e, n, off, tab, cf, usec=False),
         'no finder cut': curve(P, e, n, off, tab, cf, usecut=False),
         'no perspective': curve(P, de, dn, (0 * de, 0 * dn), tab, cf)}
    D[L] = (P, LL, X)
np.savez(os.path.join(OUT, 'a_real_curves.npz'), N=D['N'][1], cN=D['cN'][1])


def row(name, f, key=None):
    A = []
    for L in ('N', 'cN'):
        P, LL, X = D[L]
        A.append((X[key] if key else LL)[f(P)])
    s = '%-26s' % name
    for nm, a in (('N', A[0]), ('cN', A[1]), ('both', np.concatenate(A))):
        if len(a) < 200:
            s += ' | %-4s  -' % nm
            continue
        b = best(a.sum(0))
        s += ' | %-4s %5d  %5.2f +- %.2f (own %.2f)' % (nm, len(a), b[0], boot(a, 200), b[1])
    print(s, flush=True)


def steps(name, key, edges):
    for a, b in zip(edges[:-1], edges[1:]):
        row('%s %g to %g' % (name, a, b), lambda P: (P[key] >= a) & (P[key] < b))


al = lambda P: np.ones(len(P['s']), bool)
row('ALL', al)
row('NULL (turned 45 deg)', al, 'null')
row('no red star (2.3)', lambda P: ~(P['red'] > 2.3))
row('no red star (2.0)', lambda P: ~(P['red'] > 2.0))
row('a red star (2.3)', lambda P: P['red'] > 2.3)
row('both RUWE < 1.05', lambda P: P['rmax'] < 1.05)
row('a RUWE > 1.05', lambda P: P['rmax'] >= 1.05)
row('both RUWE < 1.02', lambda P: P['rmax'] < 1.02)
row('ratio > 0.07', lambda P: P['s'] > .07)
steps('ratio', 's', (0, .07, .1, .13, .16, .2))
row('slower than 1.4', lambda P: P['vt'] < 1.4)
row('slower than 1.0', lambda P: P['vt'] < 1.0)
row('Newton speeds', al, 'newton')
steps('fainter star G', 'Gf', (0, 16.8, 17.5, 18, 20))
row('both stars G > 17', lambda P: P['Gb'] > 17)
steps('distance', 'd_pc', (0, 300, 400, 600))
steps('on the sky', 'theta', (0, 2.5, 3.5, 5, 8, 99))
steps('axis ratio', 'qe', (0, .7, .8, 1))
row('long axis along the pair', lambda P: P['x'] > .5)
row('long axis across the pair', lambda P: P['x'] < -.5)
row('in between', lambda P: np.abs(P['x']) <= .5)
for k in ('correlation in cut', 'no lining up', 'no finder cut', 'no perspective'):
    row(k, al, k)
print('mean cos 2(axis - pair):', {L: round(D[L][0]['x'].mean(), 3) for L in D})

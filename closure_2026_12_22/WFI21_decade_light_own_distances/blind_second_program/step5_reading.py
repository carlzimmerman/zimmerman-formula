"""The reading: amplitudes, near and far bins, blue over red, chi-squares against halos, distance shift."""
import json, warnings
from measure import *
from scipy.optimize import brentq
from scipy.stats import chi2 as X2
warnings.filterwarnings('ignore', message='.*matmul.*')        # spurious flags of the system's matrix library; finiteness is checked below
np.set_printoptions(precision=3, suppress=True, linewidth=170)
AL = np.load(BIG+'sum_lens.npy'); AR = np.load(BIG+'sum_rand_usable.npy').sum(0); ANY = np.load(BIG+'sum_rand_any.npy').sum(0)
new = L['new']; ALL = np.ones(N, bool); PARTS = (('whole', ALL), ('new', new), ('old', ~new)); out = {}
NAMES = ['light blue', 'light red', 'middle blue', 'middle red', 'heavy blue', 'heavy red', 'light', 'middle', 'heavy']
UP, DN = scinv(L['z'], L['south'], ZERR), scinv(L['z'], L['south'], -ZERR); S0 = scinv(L['z'], L['south'])
def value(sel, stat, **k):
    w = draws('full', sel); return stat(M(AL, AR, sel=sel, **k).amp(w))[0]
def full(sel, stat, bins=(0, 1, 2, 3)):
    v, ej, eb, e = errs(M(AL, AR, sel=sel, bins=bins, s_=S0), stat=stat); assert np.isfinite(e).all()
    ez = np.abs(value(sel, stat, s_=UP, bins=bins)-value(sel, stat, s_=DN, bins=bins))/2; return v, ej, eb, ez, np.hypot(e, ez)
def chis(a, e):
    cov = np.diag(e**2+.05**2)+.04**2; I = np.linalg.inv(cov); o = np.ones(3); f = o@I@a/(o@I@o)
    q = lambda r: float(r@I@r); return q(a-1), q(a-f), f
for n, sel in PARTS:
    print('=====', n, 'lenses', sel.sum()); v, ej, eb, ez, e = full(sel, lambda a: a)
    for g in range(9): print(f'{NAMES[g]:12s} a {v[g]:.3f} +- {max(ej[g], eb[g]):.3f} (jackknife {ej[g]:.3f} bootstrap {eb[g]:.3f}; distances {ez[g]:.3f})')
    F = full(sel, fl); print('f_light %.3f jack %.3f boot %.3f distances %.3f full %.3f' % F)
    c1, cf, f = chis(v[6:9], np.maximum(ej, eb)[6:9]); print(f'chi2 against 1: {c1:.1f} for 3, chance {X2.sf(c1, 3):.2g}; best factor {f:.3f}: {cf:.2f} for 2, chance {X2.sf(cf, 2):.2g}')
    R = full(sel, lambda a: a[:, [0, 2, 4]]/a[:, [1, 3, 5]]); print('blue over red', R[0], '+-', R[4])
    B = full(sel, lambda a: np.stack([a[:, [0, 2, 4]].mean(1), a[:, [1, 3, 5]].mean(1), a[:, [0, 2, 4]].mean(1)/a[:, [1, 3, 5]].mean(1)], 1)); print('mean blue, mean red, ratio', B[0], '+-', B[4])
    # near against far, same redraws of lenses
    mn, mf = [M(AL, AR, sel=sel, bins=b, s_=S0) for b in ((0, 1), (2, 3))]; r = {}
    for k in ('full', 'jack', 'boot'): w = draws(k, sel); an, af = mn.amp(w), mf.amp(w); r[k] = np.stack([fl(an), fl(af), fl(an)-fl(af)], 1); r[k+'a'] = (an[0], af[0])
    j = r['jack']; ej = np.sqrt(19/20*((j-j.mean(0))**2).sum(0)); eb = r['boot'].std(0, ddof=1); d0 = r['full'][0]
    sh = lambda s_: np.array([value(sel, fl, bins=(0, 1), s_=s_), value(sel, fl, bins=(2, 3), s_=s_)])
    u, dn = sh(UP), sh(DN); zz = (u-dn)/2; ez = np.array([abs(zz[0]), abs(zz[1]), abs(zz[0]-zz[1])]); e = np.hypot(np.maximum(ej, eb), ez)
    print('near, far per class', r['fulla'][0][6:9], r['fulla'][1][6:9]); print('near, far, d', d0, 'jack', ej, 'boot', eb, 'distances', ez, 'full', e)
    d, s = d0[2], e[2]; word = 'NEAR BINS READ LOW, REPEATED' if d+2*s < 0 else 'NOT REPEATED' if abs(d) <= 2*s and d-2*s > -.28 else 'CANNOT TELL'
    print('Q2 on', n, ':', word, f'(d = {d:.3f} +- {s:.3f}, d + 2e = {d+2*s:.3f}, d - 2e = {d-2*s:.3f})'); e_ind = np.hypot(max(ej[2], eb[2]), np.hypot(zz[0], zz[1])); print('  near and far distance errors independent instead:', round(e_ind, 3))
    # distance shift
    ff = lambda x: value(sel, fl, shift=-x); grid = [0, .02, .05, .08, .1, .15, .2, .25]; print('f_light with all means lower by', grid, np.array([ff(x) for x in grid]))
    x1 = brentq(lambda x: ff(x)-1, 0, .4, xtol=1e-3) if ff(0) < 1 < ff(.4) else np.nan
    nf = lambda x: value(sel, fl, shift=-x, bins=(0, 1))-value(sel, fl, shift=-x, bins=(2, 3)); xs = np.arange(-.1, .41, .02); y = np.array([nf(x) for x in xs]); q = np.flatnonzero(y[1:]*y[:-1] < 0)
    x2 = [round(float(xs[i]-y[i]*(xs[i+1]-xs[i])/(y[i+1]-y[i])), 3) for i in q]
    k1 = lambda k: value(sel, fl, s_=scinv(L['z'], L['south'], -k*ZERR))-1; kk = brentq(k1, 0, 30, xtol=.01) if k1(0) < 0 < k1(30) else np.nan
    w4 = 'DISTANCES CANNOT MEND IT' if (np.isnan(x1) or x1 > .08) and F[0]+2*F[4] < 1 else 'THEY COULD' if x1/.0163 <= 2 else 'CANNOT TELL'
    print(f'Q4 on {n}: shift to f = 1: {x1:.3f} = {x1/.0163:.1f} errors of 0.0163 ({kk:.1f} if each bin moves by its own error); f + 2 full errors {F[0]+2*F[4]:.3f}; {w4}; near meets far at a shift of {x2}')
    print('other choices, f_light:', {k: round(float(x), 3) for k, x in dict(no_repair=value(sel, fl, repair=False), H_by_colour=value(sel, fl, hcol=True),
        random_any_cell=fl(M(AL, ANY, sel=sel).amp(draws('full', sel)))[0], no_random=fl(M(AL, AR*np.array([0, 0, 1.]), sel=sel).amp(draws('full', sel)))[0],
        two_errors_lower=value(sel, fl, s_=scinv(L['z'], L['south'], -2*ZERR)), bin1=value(sel & (L['z'] < .1304), fl, bins=(0,)), bin2=value(sel, fl, bins=(1,)), bin3=value(sel, fl, bins=(2,)), bin4=value(sel, fl, bins=(3,)),
        north=value(sel & (L['south'] == 0), fl), south=value(sel & (L['south'] == 1), fl)).items()})
    dd = lambda A2, **k: float(fl(M(AL, A2, sel=sel, bins=(0, 1), **k).amp(draws('full', sel)))[0]-fl(M(AL, A2, sel=sel, bins=(2, 3), **k).amp(draws('full', sel)))[0])
    print('other choices, d: no repair', round(dd(AR, repair=False), 3), 'H by colour', round(dd(AR, hcol=True), 3), 'random any cell', round(dd(ANY), 3))

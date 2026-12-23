"""AFTER THE FACT, except the three promised attacks. Canonical first, then alt for the main ones."""
from s_1_tools import *
rng = np.random.default_rng(51); d, M = load(); d = put_speed(d, M); c = lambda *k: (lambda p: p['q'][list(k)].values)
d['sh'] = np.log10(d.Dm / d.Dz); d['dn'] = np.log10(np.clip(1 + M.at(unit(d.ra, d.dec) * (d.Dm.values * .7)[:, None])[0], .1, None))
def ext(p, a0, scale=1.):
    """What an outside pull does to log speed, plain one-line rule: g + e takes the place of g in the law, linear streams give e."""
    q = p['q']; Dm = q.Dm.values; sh = 2 * np.log10(Dm / q.D.values); ms, mg = 10 ** (q.lms.values + sh), 1.33 * 10 ** (q.lmhi.values + sh)
    r = 1.10 * 10 ** (0.506 * (q.lmhi.values + sh) - 3.293) / 2; gn = T3.G * (1.12 * ms + 1.28 * mg) / r ** 2 / (a0 * T3.KMS2KPC)
    v = 600 * np.sqrt(q.x.values); e = scale * v * 1.5 * 0.3 * 70 / 0.3 ** .55 / 1000 * 3.2408e-14 / a0   # peculiar pull in a0
    B = gn + e * e / (1 + e); t = (B + np.sqrt(B * B + 4 * B)) / 2 - e; g0 = (gn + np.sqrt(gn * gn + 4 * gn)) / 2
    return 0.5 * np.log10(np.maximum(t, 1e-6) / g0), e
def one(P, cols): return fit(P, cols)[0]
for foot, a0 in FOOT.items():
    print('==', foot); P = prepare(d, a0); b0 = one(P, xy)[0]; print('main b %+.4f' % b0)
    for t, k in (('1. crowding within 4, 8 and 16 Mpc held', ('x', 'y4', 'y8', 'y16')), ('1b. and the map\'s own density', ('x', 'y4', 'y8', 'y16', 'dn'))):
        b, E, _ = errors(P, c(*k), M, rng, 150, 100, 100); print('%-52s b %+.4f +- %.4f' % (t, b[0], E.max()), flush=True)
    b1 = one(prepare(d, a0, plant=lambda p: P11 * p['S'] * p['q'].x.values), xy)[0]
    print('3. planted +11 per cent (0.0453) in the real misses: b moves by %+.4f = %+.1f per cent' % (b1 - b0, 100 * (10 ** (b1 - b0) - 1)))
    for sc in (.5, 1., 2.):
        b1 = one(prepare(d, a0, plant=lambda p: ext(p, a0, sc)[0]), xy)[0]; print('2. outside pull of a MOND-like law, strength %.1f: would move b by %+.4f' % (sc, b1 - b0))
    print('   middle outside pull %.4f a0' % np.median(np.concatenate([ext(p, a0)[1] for p in P])), flush=True)
    for k in (-.01, .01):
        d['Dc'] = d.Dm * 10 ** (k * d.x); print('4. log distance %+.2f x: b %+.4f' % (k, one(prepare(d, a0, Dcol='Dc'), xy)[0]))
    l0 = d.lms.copy(); d['lms'] = l0 + .02 * d.x; print('5. log star mass +0.02 x: b %+.4f' % one(prepare(d, a0), xy)[0]); d['lms'] = l0
    v = d[['vx', 'vy', 'vz']].values; from s_0_common import VEXT_GAL, GAL; ve = VEXT_GAL @ GAL / 600
    for k in (0., .8, 1.2): dd = d.copy(); dd['x'] = (((v - ve) * k + ve) ** 2).sum(1) if k else ((v - ve) ** 2).sum(1); print('6. %s: b %+.4f' % ('no outside flow' if not k else 'streams times %.1f' % k, one(prepare(dd, a0), xy)[0]))
    dd = d.copy(); dd['x'] = np.sqrt(d.x); print('7. speed itself, not its square (per 600 km/s): b %+.4f' % one(prepare(dd, a0), xy)[0])
    for t, o in (('8. light discs (moved log mass under 10)', 0), ('8. heavy discs', 1)):
        m = np.log10(10 ** (d.lms + 2 * np.log10(d.Dm / d.D)) + 1.33 * 10 ** (d.lmhi + 2 * np.log10(d.Dm / d.D))); print('%s: b %+.4f' % (t, one(prepare(d, a0, keep=(m >= 10) == bool(o)), xy)[0]))
    ids, cn = np.unique(d.c80, return_counts=True); v = []
    for i in ids[cn > 100]: v.append((one(prepare(d, a0, keep=d.c80 != i), xy)[0], i, int((d.c80 == i).sum())))
    v.sort(); print('9. one 80 Mpc cube out: b from %+.4f (%d discs) to %+.4f (%d discs)' % (v[0][0], v[0][2], v[-1][0], v[-1][2]), flush=True)
dv, Mv = load('map_bias.npz'); dv = put_speed(dv, Mv)
for foot, a0 in FOOT.items(): b, E, _ = errors(prepare(dv, a0), xy, Mv, rng, 150, 100, 100); print('10. variant map, %s: b %+.4f +- %.4f' % (foot, b[0], E.max()))

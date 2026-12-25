"""AFTER THE FACT: what could hide a rule of this size? Canonical footing."""
from s_1_tools import *
import io, contextlib
a0 = FOOT['canonical']; d, M, F = load(); V3 = ('E', 'T', 'P')
def C(D=d, ex=(), plant=None, field=None, **kw):
    J = Joint(rfs.prepare(D, a0, **kw)); q = J.q; e = J.e if plant is None else J.e + plant(J); out = []
    for v in V3:
        for h in ([], ['y']): out.append(J.fit(q[[v] + h + list(ex)].values, e)[0][0])
    return np.array(out)
def say(t, c): print('%-66s E %+.3f, %+.3f   T %+.3f, %+.3f   P %+.4f, %+.4f' % (t, *c), flush=True)
m = C(); say('main (alone, crowding held)', m); NEED = dict(E=1., T=1., P=.193)
# 1. how large a fault must be to hide each rule (P2, the gentlest of the depth rules)
for i, v in enumerate(V3):
    x = d[v].values - d[v].mean(); k = .05 / x.std() * 1.; sd = x.std(); r = {}
    D = d.copy(); D['Dq'] = d.Dm * 10 ** (.02 * x / sd); r['distance'] = (C(D, Dcol='Dq') - m)[2 * i:2 * i + 2] / (.02 / sd)
    D = d.copy(); D['lms'] = d.lms + .05 * x / sd; r['star mass'] = (C(D) - m)[2 * i:2 * i + 2] / (.05 / sd)
    D = d.copy(); f = 10 ** (.01 * x / sd); D['W20'] = d.W20 * f; r['width'] = (C(D) - m)[2 * i:2 * i + 2] / (.01 / sd)
    a, b = np.quantile(x, [.1, .9])
    print('1. to hide %s (needs %.3f, from tenth to nine-tenths of the discs, a0 by %.2f dex) a fault along it, in dex over that range: ' % (v, NEED[v], NEED[v] * (b - a)) + '; '.join('%s %+.3f (crowding held %+.3f)' % (n, *((NEED[v] - m[2 * i:2 * i + 2]) / z * (b - a))) for n, z in r.items()), flush=True)
# 2. what supernovae say about distances along E, T, P (the SND2 second program's own fit, map distances)
src = open(os.path.join(C23, 'SND2_discs_on_tested_distances', 'second_program', 's_2_supernovae.py')).read().split('import json; json.dump')[0]
sys.argv = ['x']; ns = {'__name__': 'sn'}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src, 'sn', 'exec'), ns)
t = pd.DataFrame(dict(ra=ns['t'].RA.values, dec=ns['t'].DEC.values, Dm=ns['dmap'])); w = F.at(t)[0]
for i, v in enumerate(V3):
    b, e, *_ = ns['errs'](ns['rs'] - ns['x'], (w[:, i],)); D = d.copy(); D['Dq'] = d.Dm * 10 ** (b[0] * d[v]); c = C(D, Dcol='Dq')[2 * i:2 * i + 2]; g = (c - m[2 * i:2 * i + 2]) / b[0]
    need = (NEED[v] - m[2 * i]) / g[0]; print('2. supernovae: log distance still on %s %+.4f +- %.4f; put into the discs the slope is %+.3f (crowding held %+.3f); its error is worth %.3f; hiding the rule needs %+.3f, %.1f errors away' % (v, b[0], e[0], *c, abs(g[0]) * e[0], need, abs(need - b[0]) / e[0]), flush=True)
# 3. the pull of the streams' masses from outside, as in RFS1
def ext(J, sc=1.):
    q = J.q; sh = 2 * np.log10(q.Dm / q.D); ms, mg = 10 ** (q.lms + sh), 1.33 * 10 ** (q.lmhi + sh); r = 1.10 * 10 ** (.506 * (q.lmhi + sh) - 3.293) / 2; gn = rfs.T3.G * (1.12 * ms + 1.28 * mg) / r ** 2 / (a0 * rfs.T3.KMS2KPC)
    e = sc * 600 * np.sqrt(q.x) * 1.5 * .3 * 70 / .516 / 1000 * 3.2408e-14 / a0; B = gn + e * e / (1 + e); return (.5 * np.log10(((B + np.sqrt(B * B + 4 * B)) / 2 - e) / ((gn + np.sqrt(gn * gn + 4 * gn)) / 2))).values
for sc in (1., 3.): say('3. outside pull times %.0f taken out of the misses' % sc, C(plant=lambda J: -ext(J, sc)))
# 4. local expansion at the floor, depth without the outside flow, wells deeper than 4 Mpc/h can see
say('4. discs where the local rate is at its floor left out (%d)' % (d.E < -.5).sum(), C(keep=d.E > -.5))
D = d.copy(); D['P'] = d.P - 87.3 * (unit(d.ra, d.dec) * (d.Dm.values * .7)[:, None] @ VEXT) / 1e6; say('5. depth without the outside flow', C(D))
say('6. star masses and gas share left as they are, colour of place: both E and P held', np.r_[C(ex=('P',))[:4], C(ex=('E',))[4:]])
q = d.dm.quantile([.2, .4, .6, .8]).values; J = Joint(rfs.prepare(d, a0)); st = np.c_[[(J.q.dm > q[i]) & (J.q.dm <= (list(q[1:]) + [99])[i]) for i in range(4)]].T * 1.; c = J.fit(st)[0]; mid = [d.E[(d.dm > a) & (d.dm <= b)].median() for a, b in zip(np.r_[-9, q], np.r_[q, 99])]
print('7. reading in five steps of density over the emptiest: %s; rule E asks %s' % (c.round(3), (np.array(mid) - mid[0]).round(3)[1:]))
# 8. blurred map: the rules taken as true at a place moved by 300 km/s along the line of sight
rng = np.random.default_rng(5); D = d.copy(); D['Dq'] = d.Dm + rng.normal(0, 300 / 70, len(d)); tv = F.at(D, 'Dq')[0]
for i, v in enumerate(V3): d['t'] = tv[:, i]; J = Joint(rfs.prepare(d, a0)); b = J.fit(J.q[[v]].values)[0][0]; z = J.fit(J.q[[v]].values, J.e + J.S * J.q.t.values)[0][0] - b; print('8. %s true at places 300 km/s off: share still seen %.2f' % (v, z))
dv, Mv, Fv = load('map_bias.npz'); say('9. variant map', C(dv))

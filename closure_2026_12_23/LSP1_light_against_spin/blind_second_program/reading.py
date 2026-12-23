"""The reading: light over the law's light by spin (A) and over the simulated halos' (f). Written after the checks, before the light was seen.
Fixed before the reading: repair for sources at the lens never below 1; 0.11 and 0.08 added in quadrature as they stand (also shown times A or f)."""
from analysis import *
S = {k: Set(k) for k in ('lenses', 'discs_own')}
for s in S.values(): s.Bo = np.maximum(1, s.Bo)
s, o = S['lenses'], S['discs_own']
cen, ls = patches(s.v)
_, lo = patches(o.v, cen=cen)
def word(A, eA, f, ef):
    z, y = (A-1)/eA, (f-1)/ef
    a = 'KEEPS UP' if abs(z) < 2 else ('STRAINED' if abs(z) < 3 else ('FALLS SHORT' if z < 0 else 'OUTRUNS'))
    b = 'TOO HEAVY' if y <= -3 else ('LEANS TO TOO HEAVY' if y <= -2 else ('FIT' if y <= 2 else 'TOO LIGHT'))
    if z <= -3: w = 'LIGHT TOO WEAK EVEN FOR THE SPIN'
    elif z >= 3: w = 'LIGHT TOO STRONG FOR THE SPIN'
    elif abs(z) < 2 and y <= -3: w = 'THE SPIN EXPLAINS THE WEAK LIGHT'
    else: w = 'CANNOT TELL'
    return z, y, a, b, w
sim, simo = sim_light(s.lm), sim_light(o.lm)
for foot, a0 in A0.items():
    print('=====', foot)
    u = light(s.lm+.35, a0)
    m = at(forecast(a0), s.lm)
    def row(nm, m=m, **k):
        A, eA, j, b = ratio(s.parts(m, u, **k), ls)
        f, ef, _, _ = ratio(s.parts(sim, u, **k), ls)
        r = word(A, np.hypot(eA, .11), f, np.hypot(ef, .08))
        r2 = word(A, np.hypot(eA, .11*A), f, np.hypot(ef, .08*f))
        print('%-28s A %.3f +- %.3f (%.3f) f %.3f +- %.3f (%.3f) z %5.2f y %5.2f %s / %s -> %s%s' % (nm, A, eA, np.hypot(eA, .11), f, ef, np.hypot(ef, .08), r[0], r[1], r[2], r[3], r[4],
              '' if r2[4] == r[4] else '   [errors times value: '+r2[4]+' z %.2f y %.2f]' % r2[:2]))
        return A, eA
    A, eA = row('MAIN')
    for nm, k in (('KiDS alone', dict(comps=(0,))), ('DECADE alone', dict(comps=(1, 2, 3, 4))), ('DECADE near sources', dict(comps=(1, 2))), ('DECADE far sources', dict(comps=(3, 4))),
                  ('rings 65 to 300', dict(rings=slice(3, 7))), ('rings 45 to 205', dict(rings=slice(2, 6))), ('rings 20 to 300', dict(rings=slice(0, 7))),
                  ('no repair', dict(boost=False)), ('random points left on', dict(rand=False)), ('z above 0.10', dict(sel=s.z > .10)), ('z below 0.14', dict(sel=s.z < .14)),
                  ('below 10.6', dict(sel=s.lm < 10.6)), ('above 10.6', dict(sel=s.lm >= 10.6))): row(nm, **k)
    row('radio speeds alone', m=at(forecast(a0, 1.), s.lm))
    row('optical speeds alone', m=at(forecast(a0, 0.), s.lm))
    print('- not on the list of rows:')
    row('KiDS repaired too', kboost=True)
    row('rings 300 to 1000', rings=slice(7, 10))
    print('by class')
    for g in range(6): row('  class %d' % g, sel=s.cls == g)
    print('by ring (20 to 1000)')
    for j in range(10): row('  %4d to %4d' % (EDGES[j], EDGES[j+1]), rings=slice(j, j+1))
    lo_, hi_ = s.parts(m, u, sel=s.lm < 10.6), s.parts(m, u, sel=s.lm >= 10.6)
    F = lambda w: (hi_[0]*w[0]).sum()/(hi_[1]*w[0]).sum()/((lo_[0]*w[0]).sum()/(lo_[1]*w[0]).sum())
    c, e = F([1.]), max(jk(F, [ls]), bs(F, [len(ls)]))
    w = 'CLIMBS AS THE SPIN' if abs(c-1) <= 2*e and (1.51-c)/e >= 3 else ('CLIMBS AS SIMULATED HALOS' if abs(c-1.51) <= 2*e and (c-1)/e >= 3 else 'CANNOT TELL')
    print('CLIMB %.2f +- %.2f -> %s' % (c, e, w))
    uo = light(o.lm+.35, a0)
    mo = light(law_mass(o.d, a0), a0)
    p, P0 = o.parts(mo, uo), s.parts(m, u)
    Ao, eo, j, b = ratio(p, lo)
    D = lambda w: (p[0]*w[1]).sum()/(p[1]*w[1]).sum()-(P0[0]*w[0]).sum()/(P0[1]*w[0]).sum()
    d, ed = D([1., 1.]), max(jk(D, [ls, lo]), bs(D, [len(ls), len(lo)]))
    fo, efo, _, _ = ratio(o.parts(simo, uo), lo)
    print('OWN SPEED: A %.3f +- %.3f; minus main %.3f +- %.3f -> %s; f %.3f +- %.3f' % (Ao, eo, d, ed, 'SAME' if abs(d) <= 2*ed else 'NOT THE SAME', fo, efo))
    ko = o.d['kind'] == 'radio'
    for nm, k in (('KiDS', dict(comps=(0,))), ('DECADE', dict(comps=(1, 2, 3, 4))), ('radio', dict(sel=ko)), ('optical', dict(sel=~ko)), ('rings 65 to 300', dict(rings=slice(3, 7)))):
        print('   own, %-16s A %.3f +- %.3f' % ((nm,)+ratio(o.parts(mo, uo, **k), lo)[:2]))
    x = o.parts(at(forecast(a0), o.lm), uo)
    print('   own discs over the light of discs of like star mass: %.3f +- %.3f' % ratio(x, lo)[:2])

"""checks of the view, no real star motion used"""
from core import *
rng = np.random.default_rng(1)
ra, dec = rng.uniform(0, 360, 5), rng.uniform(-80, 80, 5)
def eq2gal(ra, dec):
    a, d = rad(ra), rad(dec); dg, ag, ln = rad(27.128336), rad(192.859508), rad(122.932)
    b = np.arcsin(np.sin(dg)*np.sin(d)+np.cos(dg)*np.cos(d)*np.cos(a-ag))
    l = ln-np.arctan2(np.cos(d)*np.sin(a-ag), np.cos(dg)*np.sin(d)-np.sin(dg)*np.cos(d)*np.cos(a-ag))
    return np.degrees(l) % 360, np.degrees(b)
l, b = eq2gal(ra, dec); pa, pd_ = rng.normal(size=5), rng.normal(size=5); h = 1e-4
l2, b2 = eq2gal(ra+h*pa/np.cos(rad(dec)), dec+h*pd_); ml, mb = pm_to_lb(ra, dec, b, pa, pd_)
print('proper motion turned to l, b: miss', abs((l2-l)/h*np.cos(rad(b))-ml).max(), abs((b2-b)/h-mb).max())
cl, st, m = places()
q = m.sample(2000, random_state=1); L, Bb = eq2gal(q.ra.values, q.dec.values); print('l, b of the lists against mine, deg:', abs(np.cos(rad(Bb))*((L-q.l.values+180)%360-180)).max(), abs(Bb-q.b.values).max())
print('axes at the Sun (x, y, z):', axes(180, 0, 1e-9).round(3).tolist())
# a stiff cluster in pure own motion must show no slope; a known gradient must come back
c = next(cl[cl.main].iloc[[3]].itertuples()); V = own(c); r, el, eb = basis(c.l, c.b); D = c.distance_50
for name, S in (('stiff', np.zeros((3, 3))), ('gradient 20 along l, -10 along b', 20e-3*np.outer(el, el)-10e-3*np.outer(eb, eb))):
    x = rng.normal(size=(400, 3))*3; x -= np.outer(x@r, r); P = r*D+x; d = np.linalg.norm(P, axis=1); u = P/d[:, None]
    ls, bs = np.degrees(np.arctan2(u[:, 1], u[:, 0])), np.degrees(np.arcsin(u[:, 2])); _, e1, e2 = basis(ls, bs); U = V+x@S.T
    s, v = tolocal(ls, bs, (U*e1).sum(1)/(KAP*d/1e3), (U*e2).sum(1)/(KAP*d/1e3), c.l, c.b, D, V)
    print(name, 'slopes ll lb bl bb:', slope(s, v)[0].round(3))

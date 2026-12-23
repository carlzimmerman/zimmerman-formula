"""Models only; no shear is read."""
from common import *
a0 = A0['canonical']
M = 1e11
print('outside the end: ring 440-650 with end 300 over point formula: %.5f' % (ring_light(M, a0, 300.)[8]/((M+m_extra(M, 300., a0))*PT[8])))
print('at 500 kpc, end 300, over (M+extra)/(pi R^2): %.5f' % (point_light(M, a0, np.array([500.]), 300.)[0]/((M+m_extra(M, 300., a0))/np.pi/500**2/1e6)))
r = np.geomspace(1e-4, 1000, 40001)
k = 4*a0/(G*M)
rho = M*k*r/(2*np.sqrt(1+k*r*r))/(4*np.pi*r*r)
def S(x):
    s = np.linspace(0, 1, 4001)**2*np.sqrt(max(1e6-x*x, 0))
    return 2*trapz(np.interp(np.sqrt(x*x+s*s), r, rho), s)
for x in (100., 700.):
    l = np.linspace(np.log(1e-3), np.log(x), 1500)
    xs = np.exp(l)
    sg = np.array([S(y) for y in xs])
    print('light at %d kpc: plain sums %.4f, program %.4f' % (x, (2*trapz(sg*xs*xs, l)/x**2-S(x)+M/(np.pi*x*x))/1e6, point_light(M, a0, np.array([x]))[0]))
m = 1e12
c = conc(m)
rs = r200(m)/c
rh = m/(4*np.pi*rs**3*mu(c))
def m2(R):
    x = R/rs
    f = np.array([np.arccosh(1/y)/np.sqrt(1-y*y) if y < 1 else np.arccos(1/y)/np.sqrt(y*y-1) for y in x])
    return 4*np.pi*rh*rs**3*(np.log(x/2)+f)
print('halo 1e12 never ended, numeric over closed form', (halo_light(12., False)/ringmean(m2)).round(4))
h = halo_mass()
for q, n in ((RAD, 'radio'), (~RAD, 'optical')):
    print(n, 'no halo needed %.3f; log M200 at 16 50 84 99 per cent' % (h[q] == -np.inf).mean(), np.percentile(np.where(np.isfinite(h[q]), h[q], 0), [16, 50, 84, 99]).round(2), 'above 14: %.4f' % (h[q] > 14).mean())
d = np.load(WB+'/lenses.npz')
g = d['group'] == 0
lm, z = d['logmstar'][g], d['z'][g]
area = (EDGES[1:]**2-EDGES[:-1]**2)*((1-chi(z)/chi(.7)))[:, None]**2      # rough weight: sources at 0.7
for foot, a0 in A0.items():
    u = light(lm+.35, a0)
    F = at(forecast(a0), lm)
    U = u*area
    def show(n, X):
        a, b = [(U*X)[:, s].sum()/(U*F)[:, s].sum() for s in (slice(2, 7), slice(7, 10))]
        print('%-9s %-32s near %.3f far %.3f Q %.3f' % (foot, n, a, b, b/a))
    show('law 1 Mpc, canonical', at(forecast(A0['canonical']), lm))
    show('law 1 Mpc, alt', at(forecast(A0['alt']), lm))
    for rc in (300., 200., 150.): show('law ended %d' % rc, at(forecast(a0, rc), lm))
    for n, X in (('halo ended', disc_halo_light()), ('halo never ended', disc_halo_light(False)), ('halo ended, M200 at most 1e14', disc_halo_light(True, 14))): show(n, at(bylabel(X), lm))
    show('halo ended, radio alone', at(bylabel(disc_halo_light(), 1.), lm))
    show('halo ended, optical alone', at(bylabel(disc_halo_light(), 0.), lm))
    show('simulated', sim_light(lm))
    show('around, b = 1', d['around'][g])
    print('mean law light', F.mean(0).round(2))

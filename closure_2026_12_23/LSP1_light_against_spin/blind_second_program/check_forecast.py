"""Law light against plain limits, and forecast ratios against section 3 of the criteria. No shear is read."""
from common import *
M = 1e11
a0 = A0['canonical']
R = np.array([50., 100, 200])
v2 = np.sqrt(G*M*a0)
print('light at 50, 100, 200 kpc', point_light(M, a0, R), ' point + flat curve, no cut', (M/(np.pi*R*R)+v2/(4*G*R))/1e6)
r = np.geomspace(1e-3, 1000, 20001)
k = 4*a0/(G*M)
rho = M*k*r/(2*np.sqrt(1+k*r*r))/(4*np.pi*r*r)
def S(x):
    s = np.linspace(0, 1, 8001)**2*np.sqrt(max(1e6-x*x, 0))
    return 2*trapz(np.interp(np.sqrt(x*x+s*s), r, rho), s)
xs = np.linspace(0.01, 100, 2001)
sg = np.array([S(x) for x in xs])
print('by plain line-of-sight sums at 100 kpc', (2*trapz(sg*xs, xs)/1e4-sg[-1]+M/(np.pi*1e4))/1e6)
l = np.load(B+'/lenses.npz')
lm = l['logmstar']
c = l['cls']
area = (EDGES[1:]**2-EDGES[:-1]**2)[None]*np.ones(len(lm))[:, None]
def amp(num, den, u, q):
    r = slice(2, 7)
    return (u*num*area)[q][:, r].sum()/(u*den*area)[q][:, r].sum()
u = light(lm+.35, a0)
F = at(forecast(a0), lm)
rows = {'alt': at(forecast(A0['alt']), lm), 'radio': at(forecast(a0, 1.), lm),
        'optical': at(forecast(a0, 0.), lm), 'simulated': sim_light(lm)}
for n, X in rows.items():
    print('%-10s' % n, *['%.2f' % amp(X, F, u, c == i) for i in range(6)],
          'all %.3f below %.2f above %.2f' % (amp(X, F, u, c >= 0), amp(X, F, u, lm < 10.6), amp(X, F, u, lm >= 10.6)))
for w in (.03, .05, .1): print('bell width', w, '%.3f' % amp(at(forecast(a0, h=w), lm), F, u, c >= 0))
d = np.load(B+'/discs.npz')
m = law_mass(d, a0)
n = np.log10(10**d['logmstar_own']+10**d['loggas'])
for kd in ('radio', 'optical'):
    q = d['kind'] == kd
    print(kd, 'law mass over own mass, log: median %.3f, 16 and 84 per cent %.3f %.3f' % ((np.median((m-n)[q]),)+tuple(np.percentile((m-n)[q], [16, 84]))))
print('class means of the law light, 45 to 300 kpc', [np.round(F[c == i].mean(0)[2:7], 1).tolist() for i in range(6)])

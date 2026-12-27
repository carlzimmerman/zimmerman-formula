import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
G = 0.00430091; A, B = .0153, -.0119; W = A - B; T = 4*A*W
pc = 3.0856775814913673e16
print('a0 in (km/s)^2/pc', 9.3603e-11*pc/1e6, 1.1312e-10*pc/1e6)
f = 4*np.pi*G*.1; nu2 = f + 2*(A*A - B*B)
print('T', T, 'nu2', nu2, 'nu2/T right sign', nu2/T, 'wrong sign', (f - 2*(A*A - B*B))/T)
a0s = (2.888, 3.4905)
def law(a, n): return (n + np.sqrt(n*n + 4*a*n))/2
for M in (250, 80, 2900):
    r = (G*M/T)**(1/3)
    print('M', M, 'rN', r, 'a0/pull', [a/(T*r) for a in a0s], 'factor', [law(a, T*r)/(T*r) for a in a0s], 'fourth-root estimate', [r*(a/T/r)**.25 for a in a0s])
    print('   door of the law', [brentq(lambda q: law(a, G*M/q**2) - T*q, r, 300) for a in a0s])
for q in (100, 250): print('a0/pull', q, 'belongs to M =', [T*(a/T/q)**3/G for a in a0s])
rN = (G*250/T)**(1/3)
print('law_keeps_250: left', 1.5**2/2 + .0062*rN**2/2 + T*33**2/2, 'right', [np.sqrt(a*G*250)*np.log(33/rN) for a in a0s])
print('newton_lets_go speed, 250 suns', np.sqrt(G*250/rN))
print('last surface out of the disc, z/rN', brentq(lambda z: nu2/T*z*z/2 - 1/z + 1.5, .05, .66))
print('--- tide over pull when the mass is spread out (Plummer, half mass inside h rN)')
for h in (.15, .3, .45, .6):
    a = h/1.3048
    m = lambda r: (r*r/(r*r + a*a))**1.5
    print('  h', h, 'quarter: 1/%.1f' % (m(.25)/.25**3), 'half: 1/%.2f' % (m(.5)/.5**3), 'squeeze over pull at a quarter: %.3f' % (nu2/T*.25**3/m(.25)))
print('--- MOND')
for a in a0s:
    x = .0272**2*8178/a; L = 1/(1+x); K = -1/(2+x); L2 = 1/(1+x*x)
    print('x', x, 'along', (1+x)/x, 'across', (1+x)/x/np.sqrt(1+L), 'stretch', np.sqrt(1+L), 'second theory pulls', 1/(1+K/2), 'standard/ours', (np.sqrt(1+L2)-1)/(np.sqrt(1+L)-1))
    y = brentq(lambda y: y/(1-np.exp(-np.sqrt(y))) - x, 1e-3, 50); s = np.sqrt(y); K2 = -s/2*np.exp(-s)/(1-np.exp(-s)); LL = -K2/(1+K2)
    print('   curve of MLS16: L', LL, 'stretch', np.sqrt(1+LL))
print('--- shape')
for q in (1.15, 3):
    r = lambda t: np.hypot(q*np.cos(t), np.sin(t)); c = lambda t: ((q*np.cos(t))**2 - np.sin(t)**2)/r(t)**2
    m = quad(c, 0, 2*np.pi)[0]/2/np.pi; Q = quad(lambda t: r(t)*c(t), 0, 2*np.pi)[0]/quad(r, 0, 2*np.pi)[0]
    print('q', q, 'plain mean', m, '(q-1)/(q+1)', (q-1)/(q+1), 'Q of equation (5), weight r:', Q)
q = 1.15; tt = np.linspace(0, 2*np.pi, 4001)[:-1]; k = (np.cos(tt)/q)**2 + np.sin(tt)**2
for R in (.25, .5, 1, 2, 1e3):
    w = 1/(1 + k*R*R); print('  Plummer drawn out by 1.15, stars counted inside a CIRCLE of R/scale', R, ': mean cos2a', (w*np.cos(2*tt)).sum()/w.sum())
print('--- tide, energy')
V0, Vp, R0 = W*8178, -(A+B), 8178.
V = lambda r: V0 + Vp*(r - R0)
def tide(x, y):
    r = np.hypot(R0+x, y); c = W*W - (V(r)/r)**2
    return np.array([c*(R0+x), c*y])
print('tide by differences', tide(1, 0) - tide(0, 0), tide(0, 1) - tide(0, 0), 'T', T)
def F(t, s):
    x, y, z, u, v, w = s; k = G*250/(x*x+y*y+z*z)**1.5
    return [u, v, w, T*x + 2*W*v - k*x, -2*W*u - k*y, -nu2*z - k*z]
E = lambda s: (s[3]**2+s[4]**2+s[5]**2)/2 - T*s[0]**2/2 + nu2*s[2]**2/2 - G*250/np.sqrt(s[0]**2+s[1]**2+s[2]**2)
S = solve_ivp(F, (0, 1000), [1, 3, 1, .1, .2, .1], rtol=1e-11, atol=1e-12, method='DOP853')
print('energy at start and end', E(S.y[:, 0]), E(S.y[:, -1]))
print('--- slopes')
rng = np.random.default_rng(1); x = rng.normal(0, 2, 20000); y = -.4*x + rng.normal(0, .5, 20000)
sl = lambda l, v: np.cov(l, v)[0, 1]/np.var(l, ddof=1)
print('leaning train at rest in the turning frame: slope at f=0', sl(x, -W*y), 'at f=90', sl(y, W*x))
x = rng.normal(0, 2, 200000); y = rng.normal(0, 1, 200000); g = np.pi/4
print('cluster long along x, sx=1: equation (3) says 0.5 at f=45 degrees, the fitted slope is', sl(x*np.cos(g)+y*np.sin(g), x*np.cos(g)))
print('--- mass of the two depths')
X = .0272**2*8178/2.888; L = 1/(1+X); K = -1/(2+X)
print('first theory: plane', quad(lambda r: r*(1+L)/(1+(1+L)*r*r)**1.5, 0, np.inf)[0])
print('second theory: sphere', quad(lambda c: (1+K/2*(1-c*c))/2, -1, 1)[0], 'asked by the source', 1+K/3)
print('10 km/s/kpc in a million years', .01*1.022712)

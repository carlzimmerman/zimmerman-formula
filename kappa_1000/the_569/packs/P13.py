"""Small checks for pack P13. Units u = a0^2/(4 pi G) = 1, 8 pi G/c^4 = 1 in T320."""
from math import log, sqrt, pi
W = lambda D: -log(1 - D) - D          # energy of the push, load D, strength E = D/(1-D)

print('T320 closed space S2 x dS2 with push flux: f2 = second derivative of f = 1 - 2M/r - (1/r) int (rho+W) r^2 dr, D = Q/r^2')
def fpp(E, rho):
    """f'' on the double horizon, by finite differences of f' at f = 0"""
    D = E/(1 + E); r = 1/sqrt(rho + W(D)); Q = D*r*r
    g = lambda y: 1/y - y*(rho + W(Q/(y*y)))
    h = 1e-5*r
    return (g(r + h) - g(r - h))/(2*h), g(r)
for E in (0.1, 0.5, 1.0, 3.0):
    s = E - log(1 + E)
    print(' E=%.1f  s=E-ln(1+E)=%.5f  f2 at 0.5s %+.5f  at s %+.1e  at 2s %+.5f  kappa=sqrt(4pi/s)=%.4f'
          % (E, s, fpp(E, .5*s)[0], fpp(E, s)[0], fpp(E, 2*s)[0], sqrt(4*pi/s)))

print('T325 mean pressure of push ripples over their energy: p/W = -1 + (2/3) D E/W')
for E in (0.001, 0.07, 0.3, 1.0, 10.0, 1000.0):
    D = E/(1 + E); w = W(D); print(' E=%-7g p/W=%.5f' % (E, -1 + 2*D*E/(3*w)))
print(' p at E=1: %.5f, 5/6-ln2 = %.5f' % (-W(.5) + 1/3, 5/6 - log(2)))

print('T310 shells of calm charge at rest, own push minus own pull = a0 D^2/(1-D), plus H^2 r with H = 1')
def crossed(a0, D0):
    n = 40; r = [(i + 1)/n for i in range(n)]
    m = [D0*a0*q**2.5*(1 + .05*q) for q in r]; v = [0.0]*n
    dt = .002*min(1, 1/sqrt(a0*D0*D0 + 1e-30)); t = 0; steps = 0
    def acc(r): return [a0*(k/(q*q*a0))**2/(1 - k/(q*q*a0)) + q for k, q in zip(m, r)]
    a = acc(r)
    while t < 3 and steps < 20000:
        v = [x + .5*dt*y for x, y in zip(v, a)]; r = [x + dt*y for x, y in zip(r, v)]
        a = acc(r); v = [x + .5*dt*y for x, y in zip(v, a)]
        if any(r[i + 1] <= r[i] for i in range(n - 1)): return True
        t += dt; steps += 1
    return False
for a0 in (.01, 1., 100., 1e4): print(' a0/(H^2 R)=%-7g shells crossed: %s' % (a0, crossed(a0, .1)))

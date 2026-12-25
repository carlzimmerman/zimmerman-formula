"""Checks for pack P19. Plain Python, prints the same each time."""
from math import sqrt, log, pi, sin
w = lambda D: -log(1-D)-D                 # push energy, units a0^2/(4 pi G)
E = lambda D: D/(1-D)
W_E = lambda e: log(1+e)-e/(1+e)
def simpson(f, a, b, n=20000):
    h = (b-a)/n
    return h/3*(f(a)+f(b)+sum((4 if i % 2 else 2)*f(a+i*h) for i in range(1, n)))
kap = lambda s: sqrt(4*pi/s)
print('T453: load 1/2 on each of two equal units: s = w(1/2) = %.6f, kappa = %.4f' % (w(.5), kap(w(.5))))
print('T457: lowest value of w(D) - e D over D, against ln(1+e) - e:')
for e in (0, .25, .5, 1):
    m = min(w(i/1e5)-e*i/1e5 for i in range(99999))
    print('   e=%.2f  grid %.6f  formula %.6f' % (e, m, log(1+e)-e))
s = 2/pi*simpson(lambda c: sin(c)**2*W_E(sin(c)), 0, pi)
q = 2/pi*simpson(lambda c: sin(c)**2*sin(c)**2/2, 0, pi)
print('T458: mean energy on the three-sphere, E = sin(chi): form B s = %.6f kappa = %.5f; quadratic s = %.6f kappa = %.5f' % (s, kap(s), q, kap(q)))
print('T460: 2w - D E, answer of the push energy to a0 at fixed flux:')
for D in (.01, .07, .3, .6, .9, .99):
    print('   D=%.2f  %.6g' % (D, 2*w(D)-D*E(D)))
print('T465: integral of sqrt(m) dm from 0 to 1 = %.5f; a0 = 2 (9/10)^2 c H_L/x = %.4f c H_L/x' % (simpson(sqrt, 0, 1), 2*.81))
K = lambda r: (2-3*r*r)/(r*sqrt(1-r*r))
print('T466: wall at r (units c/H): growth rate squared, -sqrt(f) dK/dr numerically and (2-r^2)/(r^2(1-r^2)):')
for r in (.05, .3, .6, sqrt(2/3), .9, .99):
    h = 1e-6
    print('   r=%.4f K=%.4f  %.3f  %.3f' % (r, K(r), -sqrt(1-r*r)*(K(r+h)-K(r-h))/(2*h), (2-r*r)/(r*r*(1-r*r))))
print('T471: largest of D y - w(D) against y - ln(1+y):')
for y in (.5, 1, 5):
    print('   y=%.1f  %.6f  %.6f' % (y, max(y*i/1e5-w(i/1e5) for i in range(99999)), y-log(1+y)))
# T466, second reading: stability against heat instead of motion. Region between wall and horizon, small mass m in the middle,
# K and the wall's conformal temperature: d ln(beta)/dm at fixed K should be 2 - 1/(r(2-r^2)); its zero is the edge of stability.
def bis(f, a, b):
    fa = f(a)
    for _ in range(200):
        c = (a+b)/2
        if (f(c) > 0) == (fa > 0): a = c
        else: b = c
    return (a+b)/2
def lnbeta(r0, m):
    f = lambda r: 1-r*r-2*m/r
    fp = lambda r: -2*r+2*m/r**2
    k = lambda r: (fp(r)/2+2*f(r)/r)/sqrt(f(r))
    r = bis(lambda r: k(r)-K(r0), r0-.01, r0+.01)
    rc = bis(f, .9, 1.1)
    return -log(-fp(rc))+log(f(r))/2-log(r)
print('T466 heat reading: slope of ln beta, numeric and formula:')
for r in (.2, .5, .8):
    print('   r=%.1f  %.5f  %.5f' % (r, (lnbeta(r, 1e-5)-lnbeta(r, -1e-5))/2e-5, 2-1/(r*(2-r*r))))
r = bis(lambda r: 2*r*(2-r*r)-1, .1, .5)
print('   edge at r = %.6f c/H, pull there %.6f c H_L, kappa %.4f' % (r, r/sqrt(1-r*r), r/sqrt(1-r*r)*sqrt(8*pi/3)))

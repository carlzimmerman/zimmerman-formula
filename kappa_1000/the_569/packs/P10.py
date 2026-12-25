"""Pack P10: small checks behind the rows. No input files, no argument, same output each time."""
import math, random
pi = math.pi
qk = lambda q: q*math.sqrt(8*pi/3)          # a0 = q c H_L -> kappa
def bis(f, a, b):
    fa = f(a)
    for _ in range(200):
        m = (a+b)/2
        if (f(m) > 0) == (fa > 0): a = m
        else: b = m
    return (a+b)/2

print('T226, T235: curvature of push energy less self-gravity, units a0^2/(4 pi G): along the flux 1/(1-D)^2-1, across it D/(1-D)')
print('  smallest over 0<D<1:', min(min(1/(1-d)**2-1, d/(1-d)) for d in [i/1000 for i in range(1, 1000)]))

print('T227: least push in c H_L for a ball at rest at its balance radius x c/H_L, held to v = H r at its own horizon')
for x in (1e-4, 1e-3, 1e-2, 0.1, 1/math.sqrt(3)): q = abs(round((1-3*x*x)/(2*x*(1-2*x*x)), 9)); print('  x=%.4g  q=%.4g  kappa=%.4g' % (x, q, qk(q)))

print('T228: ball radius at which the wave n of the three-sphere averages to zero (integral of sin((n+1)t) sin t)')
F = lambda n, t: math.sin(n*t)/(2*n)-math.sin((n+2)*t)/(2*(n+2))
for n in (1, 2, 3):
    t = 0.01
    while t < pi-0.002 and F(n, t)*F(n, t+0.001) > 0: t += 0.001
    print('  n=%d  %s' % (n, 'only the whole sphere, pi' if t >= pi-0.003 else 'first zero %.5f' % bis(lambda s: F(n, s), t, t+0.001)))
print('  flat space: first root of tan z = z: %.5f' % bis(lambda z: math.sin(z)-z*math.cos(z), 4, 4.7))

print('T231: Pleijel share in three dimensions 9/(2 pi^2) = %.5f' % (9/(2*pi**2)))

print('T233: squashed three-sphere, Ric33 = 2e^2, Ric11 = 4-2e^2; drift^2 = 4(1-e^2), curvature constant 2e^2')
for e in (0.1, 0.5, 0.9, 1.0): print('  e=%.1f  drift^2/constant = %.4g' % (e, 2*(1-e*e)/(e*e)))

print('T236: threshold (1+lam) = pi^2/(4 t^2) on the unit three-sphere')
for lam in (-0.75, 0.75): print('  lam=%+.2f  ball radius %.5f  (pi = %.5f)' % (lam, pi/2/math.sqrt(1+lam), pi))

print('T243: flux field: sideways pressure minus energy, units a0^2/(4 pi G), and w of the averaged stress (T248)')
for d in (0.01, 0.1, 0.5, 0.9, 0.99):
    W = -math.log(1-d)-d; ED = d*d/(1-d)
    print('  D=%.2f  p_side-W = %.4g   w = %.4f' % (d, ED-2*W, (2*ED-3*W)/(3*W)))

print('T244: pull at the surface h = 2 H_L: flat band, then round shells of growing mass')
r = pi/6; N = lambda r: math.sin(1.5*r)/math.cos(1.5*r)**(1/3); e = 1e-5
print('  flat band q = %.5f' % ((N(r+e)-N(r-e))/(2*e)/N(r)))
for u in (1/math.sqrt(2), 0.6, 0.5, 1/math.sqrt(6)): print('  u=%.4f  G M H/c^3=%.4f  inward pull q=%.4f' % (u, u/2-u**3, 1/(2*u*u)-2))

print('T245: flat for a time, then infinitely steep; flips at rate k; mean escape time in L^2/D')
f = lambda k: 2*(math.cosh(math.sqrt(k))-1)/k + 1/(2*k)
a, b = 0.1, 20.
for _ in range(200):
    c, d = a+(b-a)/3, b-(b-a)/3
    if f(c) < f(d): b = d
    else: a = c
print('  best k = %.5f, least time = %.5f' % (a, f(a)))

print('T246: growth rate per layer of the unit-determinant random chain, spread 1 in ln(a0/g_N)')
rnd = random.Random(1)
for lb in (0, 2, 4, 8, 16, 32):
    L0 = lb*math.log(10); y = L0/2; s = 0.; n = 300000   # y = ln nu
    for i in range(n):
        l = L0 + rnd.gauss(0, 1); z = l-y                 # nu' = 1 + b/nu
        y = max(z, 0)+math.log1p(math.exp(-abs(z)))
        s += y-l/2
    print('  a0/g_N=1e%-2d  random %.4f   without chance %.3g' % (lb, s/n, math.asinh(0.5*10**(-lb/2))))

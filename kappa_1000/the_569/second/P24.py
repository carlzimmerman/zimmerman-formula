"""Pack P24: the small computations. One thread, fixed seed. Prints the same each time."""
import os
os.environ['OMP_NUM_THREADS'] = '1'
import numpy as np
from math import *

print('T604 spectrum k^2 exp(-k^2) in 3 dimensions: never negative, zero at k = 0.')
k = np.linspace(0, 12, 24001)
def corr(r):
    f = k**2*np.exp(-k**2)*k**2*np.sinc(k*r/pi)
    return float(np.sum(f)*(k[1]-k[0]))
for r in (0.0, 1.0, 2.0, 2.4, 2.5, 3.0, 5.0):
    print('   r = %.1f  correlation / closed form (3/2 - r^2/4) exp(-r^2/4): %.6f  %.6f' % (r, corr(r)/corr(0)*1.5, (1.5-r*r/4)*exp(-r*r/4)))
print('   last sign change of correlation at sqrt(6), of the spectrum at 0: product 0')
print('   A^2 from the sphere-packing bound 0.7798 on density: r = %.4f, r^2 = %.4f' % (2*(0.7798*3/(4*pi))**(1/3), 4*(0.7798*3/(4*pi))**(2/3)))

print('T609 squashed three-spheres, metric s1^2 + s2^2 + L^2 s3^2 (round at L = 1, curvature 6)')
for L in (1.0, 0.8, 0.5, 0.2, 0.01):
    base, fib = 4-2*L*L, 2*L*L
    w2 = 4*(base-fib)
    print('   L = %.2f  drift theta^2 = %.4f  scalar curvature = %.4f  ratio = %.4f' % (L, w2/4, 2*base+fib, (w2/4)/(2*base+fib)))

print('T611 time-optimal return with stretching, x\'\' = x - a u, |u| <= 1, total time 1')
t1 = asinh(sinh(1)/2)
print('   switch at %.6f, x0/a = %.6f and %.6f' % (t1, 1-2*exp(-t1)+exp(-1), exp(1)+1-2*exp(t1)))
x, v, n = 1-2*exp(-t1)+exp(-1), 0.0, 20000
for i in range(n):
    u = 1.0 if (i+0.5)/n < t1 else -1.0
    h = 1.0/n
    xm, vm = x+h/2*v, v+h/2*(x-u)
    x, v = x+h*vm, v+h*(xm-u)
print('   orbit by steps ends at x = %.1e, v = %.1e' % (abs(round(x, 4)), abs(round(v, 4))))

print('T615 Z2 gauge theory in four dimensions at the self-dual coupling, 8^4')
beta = 0.5*log(1+sqrt(2)); L = 8
par = np.indices((L,)*4).sum(0) % 2
def staples(U, m):
    s = np.zeros((L,)*4, np.int16)
    for n_ in range(4):
        if n_ == m: continue
        s += U[n_]*np.roll(U[m], -1, n_)*np.roll(U[n_], -1, m)
        d = np.roll(U[n_], 1, n_)*np.roll(U[m], 1, n_)*np.roll(np.roll(U[n_], -1, m), 1, n_)
        s += d
    return s
def run(cold, sweeps=300, skip=100):
    rng = np.random.default_rng(1)
    U = np.ones((4,)+(L,)*4, np.int16) if cold else rng.choice(np.array([-1, 1], np.int16), (4,)+(L,)*4)
    out = []
    for t in range(sweeps):
        for m in range(4):
            for p in (0, 1):
                s = staples(U, m)
                new = np.where(rng.random((L,)*4) < 1/(1+np.exp(-2*beta*s)), 1, -1)
                U[m] = np.where(par == p, new, U[m])
        if t >= skip:
            out.append(sum(float((staples(U, m)*U[m]).mean()) for m in range(4))/24)
    return float(np.mean(out))
lo, hi = run(False), run(True)
print('   mean face: disordered start %.3f, ordered start %.3f, mean %.4f (duality: %.4f), step %.3f' % (lo, hi, (lo+hi)/2, 1/sqrt(2), hi-lo))
print('   w(0.07) = %.6f' % (-log(0.93)-0.07))

print('T619 two-spin teleportation: energy drawn over energy put in, against coupling/field u')
for u in (0.3, 1, 3, 10, 100):
    a = 1+2*u*u
    print('   u = %5.1f   %.5f' % (u, a*(sqrt(1+(u/a)**2)-1)))

print('T622 isothermal ball: largest pull in units of sound speed times sqrt(4 pi G rho_centre)')
def rk(f, y, t, h):
    k1 = f(t, y); k2 = f(t+h/2, y+h/2*k1); k3 = f(t+h/2, y+h/2*k2); k4 = f(t+h, y+h*k3)
    return y+h/6*(k1+2*k2+2*k3+k4)
f = lambda t, y: np.array([y[1], exp(-y[0])-2*y[1]/t])
t, h = 1e-3, 0.01; y = np.array([t*t/6, t/3]); best = (0, 0)
while t < 15:
    y = rk(f, y, t, h); t += h
    if y[1] > best[0]: best = (float(y[1]), t)
print('   largest slope %.4f at radius %.2f' % best)

print('T627 Townes profile R\'\' + R\'/r - R + R^3 = 0')
def g(t, y): return (y[1], y[0]-y[0]**3-y[1]/t, 2*pi*t*y[0]**2)
def shoot(R0, h):
    t = 1e-4; y = (R0, (R0-R0**3)*t/2, 0.0)
    ad = lambda a, b, c: tuple(p+c*q for p, q in zip(a, b))
    while t < 14:
        k1 = g(t, y); k2 = g(t+h/2, ad(y, k1, h/2)); k3 = g(t+h/2, ad(y, k2, h/2)); k4 = g(t+h, ad(y, k3, h))
        y = tuple(y[i]+h/6*(k1[i]+2*k2[i]+2*k3[i]+k4[i]) for i in range(3)); t += h
        if y[0] < 0: return 1, y[2]
        if y[1] > 0: return -1, y[2]
    return 0, y[2]
a, b = 2.0, 2.5
for _ in range(40):
    m = (a+b)/2; s = shoot(m, 0.01)
    if s[0] > 0: b = m
    else: a = m
print('   centre %.4f, norm %.3f' % (m, s[1]))

"""Small sums behind pack P16. Runs by itself, prints the same each time."""
from math import *
# T376: scalar QED, N charged scalars, V = lam (phi+ phi)^2, one loop:
# 16pi^2 beta_lam = 4(N+4) lam^2 - 12 e^2 lam + 6 e^4 ; 16pi^2 beta_e = N e^3/3 ; put lam = r e^2
disc = lambda N: (12 + 2*N/3)**2 - 96*(N + 4)
print('T376 discriminant for N = 1:', round(disc(1), 3), '; first whole N with a real ratio:', next(N for N in range(1, 1000) if disc(N) >= 0), '; root', round(90 + sqrt(8640), 3))
# T381: energy at the border x = eps/(1-eps), closed form against direct integration
def depth(eps, n=20000):
    X = eps/(1 - eps); h = X/n
    return -sum(((i + .5)*h/(1 + (i + .5)*h) - eps)*(i + .5)*h for i in range(n))*h
for e in (0.01, 0.07, 0.3): print('T381 eps', e, 'depth s: integral %.6e' % depth(e), 'closed %.6e' % (e*(2 - e)/(2*(1 - e)) + log(1 - e)), 'eps^3/6 %.6e' % (e**3/6))
# T386: quartic V = lam phi^4/4, weight exp(-8 pi^2 V/(3 H^4)), H = 1
def mean(f, lam, n=100000):
    b = 2*pi**2*lam/3; L = (40/b)**.25; h = L/n; a = z = 0.
    for i in range(n):
        p = (i + .5)*h; w = exp(-b*p**4); a += w*f(p); z += w
    return a/z
for lam in (0.01, 1.0):
    V = mean(lambda p: lam*p**4/4, lam); S = mean(lambda p: (lam*p**3)**2, lam)
    print('T386 lam', lam, 'mean V %.6f' % V, 'exact %.6f' % (3/(32*pi**2)), ' <V\'^2>/(<V> sqrt lam) %.5f' % (S/V/sqrt(lam)), 'exact %.5f' % (16*gamma(1.75)/gamma(.25)*sqrt(3/(2*pi**2))))
rho4, mpl = 2.3e-3, 1.22e28   # eV
print('T386 H_early (eV) if mean V = rho_DE: %.2e' % (rho4*(32*pi**2/3)**.25), ' in Planck units %.1e' % (rho4*(32*pi**2/3)**.25/mpl))
# T390: massless charged fermion on a time circle, energy(angle)/T^4
om = lambda t: -(t**4 - 2*pi**2*t**2 + 7*pi**4/15)/(12*pi**2)
print('T390 energy at angle 0 minus at angle pi, in T^4: %.5f' % (om(0) - om(pi)), ' -pi^2/12 = %.5f' % (-pi**2/12))
# T394: all copies against the first, energies as (2i+1)^2
for N in (10, 1000): print('T394 N', N, 'sum/first', sum((2*i + 1)**2 for i in range(N)), 'closed', N*(4*N*N - 1)//3)
# T395: height potential (h - 1/2)^2, h = z^2/(1+z^2): slope at the pole in z^2
h = lambda q: q/(1 + q)
q = 1e-6; print('T395 relative slope of the potential in |z|^2 at the pole: %.4f' % ((((h(q) - .5)**2)/.25 - 1)/q), '-> m^2 = -12 H^2/n')
# T399: range of a carrier with the energy scale of rho_DE
R = 1.973e-7/2.3e-3; print('T399 range %.1e m, against 1 kpc: %.1e' % (R, 3.086e19/R))
# T400: V/N = m^4 (ln(m^2/L^2) - 3/2)/(64 pi^2), L = 1, stationary point on a grid of m^2
V = lambda u: u*u*(log(u) - 1.5)/(64*pi**2)
u = min((i*1e-4 for i in range(1, 60000)), key=V)
print('T400 lowest at m^2/L^2 = %.3f (e = %.3f), V/(N m^4) = %.6e, -1/(128 pi^2) = %.6e' % (u, exp(1), V(u)/u**2, -1/(128*pi**2)))

"""Pack P26: the few numbers that algebra alone does not give. Standard library only."""
import cmath
from math import *
w = lambda D: -log(1 - D) - D
print('T657 mass over the threshold mass of a closed world, Om=0.3, OL=0.7')
for ok in (0.75, 0.01, 0.005, 0.002):
    print('   size of curvature part %.3f   M/M_threshold %.4g' % (ok, sqrt(27 / 4 * 0.7 * 0.09 / ok**3)))
print('T661 energies in a0^2/(4 pi G): stored W, dual W*, their sum, and E*D')
for E in (0.074, 1.0, 10.0, 1000.0):
    D = E / (1 + E); print('   E %8.3f  W %.5f  W* %.5f  sum %.5f  E*D %.5f' % (E, w(D), E - log(1 + E), w(D) + E - log(1 + E), E * D))
print('T669 sine-pinned wave, softness 1/(4 pi G)=1: threshold^2 / depth amplitude, for three periods')
for lam in (0.5, 1.0, 7.0):
    u = (lam / 2 / pi)**2            # softness 1 fixes the amplitude u for density 1
    thr = max(u * 2 * pi / lam * sin(i * pi / 2000) for i in range(2001))
    print('   period %.1f  threshold^2/u = %.6f   threshold/(period/2pi) = %.6f' % (lam, thr**2 / u, thr / (lam / 2 / pi)))
print('T671 double root of (w-Uk)^2 = c^2 k^2 - J^2 with c = 1: growth in place')
for J in (1.0, 3.0):
    for U in (0.0001, 0.5, 0.9, 0.999, 1.1):
        k = cmath.sqrt(-J * J / (1 / U**2 - 1)); om = k * (U * U - 1) / U
        # both w and -w solve it; residuals of the relation and of its k-derivative
        r1 = abs((om - U * k)**2 - k * k + J * J); r2 = abs(-2 * U * (om - U * k) - 2 * k)
        print('   J %.0f U %.4f  growth/J %.5f  residuals small: %s' % (J, U, abs(om.imag) / J, r1 < 1e-6 and r2 < 1e-6))
print('T678 w(D)=s and D w\'(D)-w(D) = -s together need D w\'(D) = 0; its smallest value on 0.001..0.999')
print('   %.3g, reached at the smallest load; it grows with load' % min(D * D / (1 - D) for D in [i / 1000 for i in range(1, 1000)]))
print('T682 Potts model at the self-dual point (coupling J = 1)')
for q in (5, 6, 7, 8, 10, 20):
    th = acosh(sqrt(q) / 2)
    L = 2 * (1 + 1 / sqrt(q)) * tanh(th / 2)
    for n in range(1, 400): L *= tanh(n * th)**2
    v = log((sqrt(sqrt(q) + 2) + sqrt(sqrt(q) - 2)) / 2)
    inv = 0.0
    for n in range(200):
        a = (n + 0.5) * pi**2 / (2 * v)
        if a < 600: W = 1 / (sqrt(2) * cosh(a)); inv += 4 * log((1 + W) / (1 - W))
    # the factor 4 is set by the known correlation lengths 10.56 (q = 10) and 2512.2 (q = 5)
    beta = log(1 + sqrt(q)); sig = inv / 2
    x = beta * L / sig**2
    print('   q %2d latent heat %.5f  2 x tension %.6g (length %.5g)  x = heat/tension^2 in kT %.4g  sqrt(4 pi/x) %.4g' % (q, L, inv, 1 / inv, x, sqrt(4 * pi / x)))

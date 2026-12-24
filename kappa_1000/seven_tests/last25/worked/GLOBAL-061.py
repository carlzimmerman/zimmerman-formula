# GLOBAL-061: closed three-sphere in Einstein's static balance. Units c = 1, radius a = 1, so 4 pi G rho_c = 1, Lambda = 1.
from math import sqrt, pi
import random
print("1. Eigenvalues n^2-1 of the three-sphere: " + ", ".join("n=%d: %d" % (n, n*n-1) for n in (1, 2, 3, 4)))
print("2. Growth of a density wave: d2(delta)/dt2 = [1 - S + cs2 (3 - k2)] delta;  S = push over pull")
print("   ordinary fluid, S = 0, k2 = 8: marginal at cs2 = %.3f" % (1/(8-3.)))
print("   calm charge at rest, no mean push: E = D, S = 1, cs2 = 0: rate^2 = 0 for k2 = 8, 15, 24, ... alike")
print("3. Mean push D of random direction: S along E' = 1/(1-D)^2, across E/D = 1/(1-D)")
random.seed(1)
for D in (.01, .1, .3, .6, .9):
    e1, e2 = 1/(1-D)**2, 1/(1-D)
    arith = (e1+2*e2)/3
    n = 100000; t = 0
    for _ in range(n):
        c = random.uniform(-1, 1); t += c*c*e1+(1-c*c)*e2
    harm = 3/(1/e1+2/e2)
    print("   D=%.2f  S between %.4f and %.4f (mean by dice %.4f)  rate^2 at any k2 <= %.4f" % (D, harm, arith, t/n, 1-harm))
print("   S > 1 for every D > 0 and does not contain k2: the waves always ring, the 8 never enters.")
print("4. Repair: gravity and push taken to cancel nothing, push energy as an isotropic pressure, cs2 = 1/5")
print("   s = rho_DE c^2 4 pi G/a0^2 = (5/9) D (2 D E' - E), if D goes as density^(2/3)")
def s(D): return 5/9.*D*(2*D/(1-D)**2-D/(1-D))
def p(D):                                       # pressure (2 D E - 3 w)/3 in units a0^2/4piG, w from its own integral
    n = 4000; h = D/n
    f = lambda x: x/(1-x)
    w = h/3*sum((1 if i in (0, n) else 4 if i % 2 else 2)*f(i*h) for i in range(n+1))
    return (2*D*f(D)-3*w)/3
for D in (.1, .3, .5, .8, .9):
    h = 1e-4; pw = lambda x: p(D*x**(2/3.))
    num = 5*(pw(1+h)-pw(1-h))/(2*h)/2            # cs2 = dp/dn /(rho_c c^2), rho_c = 2 rho_DE
    k = sqrt(4*pi/s(D)); print("   D=%.1f  s=%8.4f (by differences %8.4f)  kappa %.3f / %.3f" % (D, s(D), num, k, k/1.21))
a, b = .1, .99
for _ in range(100):
    m = .5*(a+b)
    if s(m) < 16*pi: a = m
    else: b = m
print("   kappa = 1/2 needs D = %.3f, by choice and not small" % a)
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")

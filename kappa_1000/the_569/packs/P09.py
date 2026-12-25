"""Numbers for pack P09: T206, T208, T211, T214, T216. Standard library only."""
from math import pi, sqrt, exp, log, sin, cos, erfc, gamma

def bis(f, a, b):
    fa = f(a)
    for _ in range(200):
        m = (a + b)/2
        if (f(m) > 0) == (fa > 0): a = m
        else: b = m
    return (a + b)/2

L = sqrt(8*pi/3)
print('T206 mean smallest level times condensate times volume (no flavours, no zero modes)')
def simp(f, a, b, n):
    h = (b - a)/n
    return h/3*(f(a) + f(b) + 4*sum(f(a + h*i) for i in range(1, n, 2)) + 2*sum(f(a + h*i) for i in range(2, n, 2)))
print('  unitary class   : %.6f  (sqrt(pi) = %.6f)' % (simp(lambda z: exp(-z*z/4), 0, 40, 4000), sqrt(pi)))
print('  orthogonal class: %.6f' % simp(lambda z: exp(-z*z/8 - z/2), 0, 60, 6000))

print('T208 one peak per four-volume; u = a0/spread, q = a0/(c H_L) = sqrt(3) u, kappa = sqrt(8 pi) u')
for name, V in (('four-sphere 8 pi^2/3', 8*pi**2/3), ('ball times one Hubble time 4 pi/3', 4*pi/3)):
    f = lambda u: log(V*9*u**4*(2*pi)**-2.5*u**3) - u*u/2
    top = sqrt(7)
    print('  %s: largest log of count %.4f' % (name, f(top)))
    if f(top) > 0:
        lo, hi = bis(f, 1e-3, top), bis(f, top, 30)
        print('    low root u = %.6f kappa = %.6f;  high root u = %.6f kappa = %.6f' % (lo, sqrt(8*pi)*lo, hi, sqrt(8*pi)*hi))

print('T214 Holtsmark law: median and mean in units of 2 pi (4/15)^(2/3) G M n^(2/3)')
# P(<b) = (2/pi) int (sin bt - bt cos bt)/t exp(-t^1.5) dt ; put t = s^2 to smooth the origin
def cum(b):
    def g(s):
        if s == 0: return 0.0
        t = s*s
        return (sin(b*t) - b*t*cos(b*t))/t*exp(-t**1.5)*2*s
    return 2/pi*simp(g, 0, 3.6, 6000)
med = bis(lambda b: cum(b) - 0.5, 0.5, 8)
mean = 4/pi*gamma(1/3)
C = 2*pi*(4/15)**(2/3)
geo = 3/(8*pi)*(32*pi/3)**(1/3)*L
print('  unit %.6f median %.6f mean %.6f' % (C, med, mean))
print('  kappa with the median %.6f, with the mean %.6f' % (C*med*geo, C*mean*geo))

print('T216 first passage of a diffusion from zero to a threshold: <t^2>/<t>^2')
for d in (1, 3):
    m1 = 1/d                    # generator (1/2) Laplacian, radius 1
    m2 = (d + 4)/(d*d*(d + 2))  # from (1/2) Laplacian T2 = -2 T1
    r = m2/m1**2
    print('  %d dimension(s): ratio %.6f, kappa from residual time %.6f, from whole period %.6f' % (d, r, 6/r*L, 3/r*L))
print('T211 kappa for bodies of x c^3/(G H_L):', ['%.3g' % (L*(2*pi**2/3)**(2/3)*x**(1/3)) for x in (1e-13, 1e-11)])

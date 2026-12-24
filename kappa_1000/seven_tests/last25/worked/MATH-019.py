# MATH-019: knotted tube of push flux. Units: a0^2/(4 pi G) for energies, a0/(4 pi G) for flux, c^2/a0 for lengths.
from math import log, pi, sqrt
RL = 16.372   # length over width, trefoil (literature, numerical upper bound)
def w(D): return -log(1-D) - D
def E(D): return D/(1-D)
def inv(v):            # tube balance v = D E - w = E - ln(1+E), solved for E by bisection
    a, b = 0.0, 1e6
    for _ in range(200):
        m = .5*(a+b)
        if m - log(1+m) < v: a = m
        else: b = m
    return .5*(a+b)
print("1. Tube balance: outside pressure v (units a0^2/4piG) against flux strength D")
print("     v      E       D     least of A(w(D)+v) at fixed flux by direct search")
for v in (0.1, 1, 5, 4*pi/0.83**2, 16*pi, 4*pi/0.29**2):
    e = inv(v); D = e/(1+e)
    # second way: minimise energy per length (w(D)+v)/D over D by golden section
    a, b = 1e-6, 1-1e-9
    f = lambda x: (w(x)+v)/x
    g = (sqrt(5)-1)/2
    for _ in range(200):
        c1, c2 = b-g*(b-a), a+g*(b-a)
        if f(c1) < f(c2): b = c2
        else: a = c1
    print("%7.3f %7.3f %7.4f %7.4f" % (v, e, D, .5*(a+b)))
print("2. Loop integral of dy = W' dl round a closed tube of length L = E L > 0 for every D > 0, but must be 0.")
print("   D = 0.5: E = %.3f;  D = 0.9: E = %.3f" % (E(.5), E(.9)))
print("3. Repair (frozen flux, 'charge' = flux through the tube): c^2 = L a0 E")
print("     v    length L   width L/%.3f   own horizon/width  kappa if v = rho_DE c^2" % RL)
for v in (1, 5, 4*pi/0.83**2, 16*pi, 4*pi/0.29**2):
    e = inv(v); D = e/(1+e); L = 1/e; wd = L/RL
    # 2GM/c^2 with M = (a0 D/4piG)(pi/4) wd^2  ->  D wd^2/8
    print("%7.3f  %8.4f  %9.5f  %12.6f  %10.3f / %.3f" % (v, L, wd, D*wd/8, sqrt(4*pi/v), sqrt(4*pi/v)/1.21))
print("Every v has a knot: nothing picks v. Largest own horizon/width (E -> 0): %.5f, never 1." % (1/(8*RL)))
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")

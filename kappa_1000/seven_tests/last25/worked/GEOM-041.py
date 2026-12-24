# GEOM-041: slices of constant expansion in de Sitter space, radius 1 (c/H_L), n = 3. Pulls in units c H_L.
from math import sqrt, pi
Q = sqrt(8*pi/3)
print("1. Limit H^2 = 4(n-1)/n^2 = %.4f, H = %.4f; flat slicing has H = 1, above it." % (8/9., sqrt(8/9.)))
print("2. Cylinders sphere x line: curvatures mu, mu, 1/mu, (1/mu + 2 mu)/3 = 1 -> mu = 1 (flat slicing) or 1/2;")
m = min((1/(x/1000.)+2*x/1000.)/3 for x in range(100, 2000))
print("   least mean curvature of any cylinder, by scan: %.4f; mu = 1/2 sits at r = sqrt(4/3) = %.4f" % (m, sqrt(4/3.)))
print("3. All round-about-a-point slices at H = 1: u = r + C/r^2, N^2 = 1 - r^2 + u^2 = 1 + 2C/r + C^2/r^4")
# check of constant mean curvature by differences
C = -1.; r = 2.; h = 1e-5
fl = lambda x: x*x*(x+C/x**2)
print("   (r^2 u)'/(3 r^2) at C=-1, r=2: %.6f" % ((fl(r+h)-fl(r-h))/(2*h)/(3*r*r)))
Cs = sqrt(16/27.)
print("   throat first appears at |C| = 4/sqrt(27) = %.4f" % Cs)
def N2(r, C): return 1+2*C/r+C*C/r**4
for C in (-.3, -.7, -.77, -1., -3.):
    lo = min((N2(x/1000., C), x/1000.) for x in range(200, 9000))
    if lo[0] > 0: print("   C=%.2f: N^2 >= %.4f, no throat, runs into r = 0 (torn there)" % (C, lo[0])); continue
    a, b = lo[1], 50.
    for _ in range(200):
        mm = .5*(a+b)
        if N2(mm, C) < 0: a = mm
        else: b = mm
    print("   C=%.2f: complete, throat r = %.4f; pull |dN/dr| at 1.1, 1.01, 1.0001 x throat: %s" % (C, b,
        ", ".join("%.2f" % abs((-2*C/x**2-4*C*C/x**5)/(2*sqrt(N2(x, C)))) for x in (1.1*b, 1.01*b, 1.0001*b))))
print("   The pull has no largest value. On the cylinder with its own even flow it is 0 (N depends on r alone).")
print("4. 'What is left over between limit and flat slicing', read four ways -> kappa canonical / alt")
for t, q in (("1 - 8/9", 1/9.), ("1 - sqrt(8/9)", 1-sqrt(8/9.)), ("sqrt(1 - 8/9)", 1/3.), ("1/sqrt(8/9) - 1", sqrt(9/8.)-1)):
    print("   q = %-16s = %.4f  kappa %.3f / %.3f" % (t, q, Q*q, Q*q/1.21))
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")

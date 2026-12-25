"""Pack P17: the few numbers that algebra does not give. Standard library only, one thread."""
from math import pi, sqrt, sin, erfc

# T403: winding series of one charged field in five dimensions, V = -A sum cos(n t)/n^5
S = lambda t: sum(sin(n*t)/n**4 for n in range(1, 400))
z5 = sum(1/n**5 for n in range(1, 4000))
t, smax = max(((i*1e-3, S(i*1e-3)) for i in range(1200, 1800)), key=lambda p: p[1])
top = 31/16*z5
print('T403 zeta(5) %.5f  V(top)-V(bottom) %.5f A  steepest slope %.5f A at %.3f rad' % (z5, top, smax, t))
print('T403 s and kappa, whole height: %.4f %.4f ; depth below mean: %.4f %.4f' % (top/smax, sqrt(4*pi*smax/top), z5/smax, sqrt(4*pi*smax/z5)))

# T409: share of matter that ever collapses, erfc(nu/sqrt2), growth frozen at a ~ rho_DE^(-1/3)
print('T409 rho_DE/today, share collapsed for ever:', [(r, round(erfc(1.0*r**(1/3)/sqrt(2)), 3)) for r in (0, .01, .1, 1, 10, 100)])

# T412: closed space with mass mu times the threshold mass; curvature share when matter/vacuum = 0.45
def ok(mu, r=0.45):
    a = (2*mu/r)**(1/3); k = 3/a**2
    return -k/(r + 1 - k)
for mu in (1, 2, 10, 100, 1000, 3000): print('T412 mass/threshold %5d  Omega_k %.4f' % (mu, ok(mu)))

# T424: relativistic star, energy = pressure + 2 V, sound speed c; units G = c = V = 1
def star(pc, h):
    f = lambda r, p, m: (-((2*p + 2)*(m + 4*pi*r**3*p)/(r*(r - 2*m))), 4*pi*r*r*(p + 2))
    r, p, m = 1e-6, pc, 0.0
    while True:
        a = f(r, p, m); b = f(r+h/2, p+h/2*a[0], m+h/2*a[1]); c = f(r+h/2, p+h/2*b[0], m+h/2*b[1]); d = f(r+h, p+h*c[0], m+h*c[1])
        pn = p + h/6*(a[0]+2*b[0]+2*c[0]+d[0]); mn = m + h/6*(a[1]+2*b[1]+2*c[1]+d[1])
        if pn <= 0:
            q = p/(p - pn); return m + q*(mn - m), r + q*h
        r, p, m = r+h, pn, mn
for h in (4e-4, 2e-4):
    M, R, pc = max((*star(2*1.02**i, h), 2*1.02**i) for i in range(0, 90))
    print('T424 step %.0e: heaviest M %.5f R %.5f GM/Rc2 %.4f centre pressure/V %.2f ; M/R^2 %.4f ; as felt at the surface %.4f' % (h, M, R, M/R, pc, M/R**2, M/R**2/sqrt(1-2*M/R)))

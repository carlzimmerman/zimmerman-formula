"""Programs for pack P11 (T252, T260, T266, T268, T275). Prints the same each time."""
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq, minimize_scalar

print('T252: product space time-radius (curvature K1) x sphere of radius R, flux Q=P R^2 fixed; units a0=1, 4piG=1, c=1')
# load D = P, E = D/(1-D), W = -ln(1-D)-D ; box r = F(r) = 1/r - k r (rho + W(Q/r^2)), k = 8piG/c^4 = 2 here
W = lambda D: -np.log(1-D)-D
for E in (0.1, 1.0, 10.0):
    D = E/(1+E); L = E-np.log(1+E); rho = L; k = 2.0
    R = 1/np.sqrt(k*(rho+W(D))); Q = D*R*R
    F = lambda r: 1/r-k*r*(rho+W(Q/r**2))
    h = 1e-5*R
    print('  E=%5.1f  rho_DE c^2 = E - ln(1+E) = %.5f  dF/dr*R^2 at balance = %.1e (0 = edge)' % (E, L, (F(R+h)-F(R-h))/(2*h)*R*R))

print('T260: effective metric -dt^2+dr^2+r^2(1+E)dOmega^2 (one choice of overall factor), r in units sqrt(GM/a0)')
def E_of(r): u = 1/r**2; return (u+np.sqrt(u*u+4*u))/2
def ricci(r):
    s = lambda q: q*np.sqrt(1+E_of(q)); h = 1e-3*r
    s0, s1, s2 = s(r), (s(r+h)-s(r-h))/(2*h), (s(r+h)-2*s(r)+s(r-h))/h**2
    return 2/s0**2-2*s1**2/s0**2-4*s2/s0
for r in (0.1, 0.5, 1.0, 2**.5, 3.0, 10.0, 100.0):
    print('  r=%8.3f E=%9.4f  R*GM/a0 = %+.5e' % (r, E_of(r), ricci(r)))

print('T266: test sheet as a static sphere in the static patch, energy 4 pi r^2 sqrt(1-r^2), r in c/H')
m = minimize_scalar(lambda r: -r*r*np.sqrt(1-r*r), bounds=(0.1, 0.99), method='bounded', options=dict(xatol=1e-10))
print('  stationary r = %.6f (sqrt(2/3) = %.6f), a MAXIMUM of the energy' % (m.x, (2/3)**.5))

print('T268: neck surface meeting the border at a right angle')
t = brentq(lambda t: t*np.tanh(t)-1, 1, 1.5)
print('  flat ball: t = %.6f, neck radius/ball radius = %.6f' % (t, 1/np.sqrt(np.cosh(t)**2+t*t)))
# static patch: minimise int r sin(th) sqrt(dr^2 + r^2(1-r^2) dth^2); set r = sin(p): integrand cos(p) sin(p) sin(th) sqrt(dp^2+sin(p)^2 dth^2)
# arc angle a: p' = cos a, th' = sin a / sin p ; geodesic of conformal factor f = cos p sin p sin th on the unit sphere
def rhs(s, y):
    p, th, a = y
    fp, ft = np.cos(2*p)/(np.sin(p)*np.cos(p)), np.cos(th)/np.sin(th)
    # curvature = normal derivative of ln f, minus frame turning cot p sin a
    return [np.cos(a), np.sin(a)/np.sin(p), -np.sin(a)*fp+np.cos(a)*ft/np.sin(p)-np.cos(p)/np.sin(p)*np.sin(a)]
def end(r0, eps=1e-3):
    ev = lambda s, y: y[0]-(np.pi/2-eps); ev.terminal = True
    up = lambda s, y: y[1]-0.02; up.terminal = True
    dn = lambda s, y: np.cos(y[2])+0.0; dn.terminal = True; dn.direction = -1
    o = solve_ivp(rhs, [0, 20], [np.arcsin(r0), np.pi/2, -np.pi/2], events=[ev, up, dn], rtol=1e-10, atol=1e-12)
    return o
for r0 in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.65, 0.7, 0.75, 0.8, 0.9):
    o = end(r0); print('  r0=%.2f ends at p=%.5f th=%.4f a=%.5f' % (r0, o.y[0, -1], o.y[1, -1], o.y[2, -1]))
g = lambda r0, e: end(r0, e).y[2, -1]
for e in (1e-3, 1e-4):
    lo, hi = 0.5, 0.6          # turns back one way below, the other way above: the surface that reaches the horizon lies between
    for _ in range(40):
        mid = (lo+hi)/2
        if g(mid, e) > 0: lo = mid
        else: hi = mid
    o = end(lo, e); print('  static patch: neck radius = %.5f c/H, farthest p = %.5f of %.5f, angle th = %.4f' % (lo, o.y[0].max(), np.pi/2, o.y[1, -1]))

print('T275: string tension in units a0^2/(4 pi G) x radius^2, load D = r1/r, energy between r1 and X r1')
for X in (1e1, 1e2, 1e3, 1e4):
    # split the range so that the edge r = r1 (logarithm) is handled well
    v = sum(quad(lambda u: 2*np.pi*np.exp(2*u)*W(np.exp(-u)), a, b, limit=200)[0] for a, b in ((0, .1), (.1, 1), (1, np.log(X))) if b > a)
    print('  X = %7.0f  tension = %.4f   minus pi ln X = %.4f' % (X, v, v-np.pi*np.log(X)))

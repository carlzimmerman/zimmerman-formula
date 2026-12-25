"""Pack P25: the small sums behind the rows. One thread, a few seconds, same print each time."""
import os
os.environ['OMP_NUM_THREADS'] = os.environ['OPENBLAS_NUM_THREADS'] = os.environ['VECLIB_MAXIMUM_THREADS'] = '1'
import numpy as np, sympy as sp
from math import pi, sqrt, exp, log, gamma
from scipy.linalg import solve_banded
from scipy.optimize import brentq
from scipy.integrate import solve_ivp

# T634: ball of de Sitter space (H = c = 1), wall at r with fixed K, moving as a sphere: r'^2 = (K r/3 + C/r^2)^2 - f
r, R, K, C = sp.symbols('r R K C', positive=True)
f = 1 - r**2
V = f - (K*r/3 + C/r**2)**2
s = sp.sqrt(1 - R**2)
KK, CC = (2 - 3*R**2)/(R*s), R**2/(3*s)
sub = lambda e: sp.simplify(e.subs({K: KK, C: CC}).subs(r, R))
print('T634 at rest: V, dV =', sub(V), sub(sp.diff(V, r)), ' growth rate^2 =', sp.factor(sub(-sp.diff(V, r, 2)/2)))

# T638: curvature of Jacobi's metric. Base: -A a da^2 + B a^3 dy^2, factor F = a^3 (rho + w y^2/2)
a, A, B, rho = sp.symbols('a A B rho', positive=True); y, w = sp.symbols('y w', real=True)
F = a**3*(rho + w*y**2/2)
E_, G_ = -A*a*F, B*a**3*F
q = sp.sqrt(-E_*G_)      # Lorentzian sign: K = -(1/(2q)) [d_a(G_a/q) + d_y(E_y/q)] times sign of (E G)
curv = sp.simplify(((sp.diff(sp.diff(G_, a)/q, a) + sp.diff(sp.diff(E_, y)/q, y))/(2*q)).subs(y, 0))
print('T638 curvature at the calm point =', curv)

# T640: steady layer c'' - x c' - 3 c = 0
sol = solve_ivp(lambda x, u: [u[1], x*u[1] + 3*u[0]], [0, 3], [1, -2*sqrt(2/pi)], rtol=1e-12, atol=1e-14)
print('T640 wall slope 2 sqrt(2/pi) = %.5f; c(3) with it = %.4f (dies away)' % (2*sqrt(2/pi), sol.y[0, -1]))

# T644: lowest rate of x lap f - w'(r) f' on the ball, wall at r = 1, w = -ln(1-r) - r
def rate(x, n=3000):
    e = 1 - (1 - np.linspace(0, 1, n + 1))**2            # grid drawn together at the wall
    e = np.unique(e); c = (e[1:] + e[:-1])/2
    p = lambda r: r**2*((1 - r)*np.exp(r))**(1/x)
    m = p(c)*np.diff(e)
    t = np.linspace(0, 1, 9)[1:] - 1/16
    k = []
    for lo, hi in zip(c, np.append(c[1:], 1.0)):
        if hi < 1: k.append(1/np.mean(1/p(lo + (hi - lo)*t))/(hi - lo))
        else:      # last half cell: integral of (1-r)^(-1/x) done exactly
            k.append(exp(1/x)*(1 - 1/x)/(1 - lo)**(1 - 1/x))
    k = x*np.array(k); d = k.copy(); d[1:] += k[:-1]
    M = np.zeros((3, n)); M[0, 1:] = -k[:-1]; M[1] = d; M[2, :-1] = -k[:-1]
    u = np.ones(n)
    for _ in range(60):                                  # inverse iteration
        v = solve_banded((1, 1), M, m*u); l = (v*m*u).sum()/(v*m*v).sum(); u = v/np.abs(v).max()
    return l
for x in (1.05, 1.5, 2, 3, 5, 10, 30):
    l = rate(x); print('T644 x = %5.2f  rate = %8.4f  pi^2 x - rate = %.4f  kappa = 3 sqrt(8 pi/3)/rate = %.4f' % (x, l, pi**2*x - l, 3*sqrt(8*pi/3)/l))

# T646
z = brentq(lambda z: z/2 - 1 + exp(-z), 1, 2); print('T646 z = %.6f' % z)

# T649: thrust of fixed size a = 1, answering the sign of the position one unit of time late
def relay(n=12):
    v, out = 1.0, []
    for _ in range(n):
        v = sqrt((v + 1)**2 + 2*(v + .5)); out.append(v)
    return out
print('T649 speed at successive crossings:', ' '.join('%.2f' % v for v in relay()))

# T652: chance that an element of a percolation order is a post, prod (1-q^i)^2
for p in (.1, .3, .5, .9):
    P, t = 1.0, -log(1 - p)
    for i in range(1, 2000): P *= (1 - (1 - p)**i)**2
    print('T652 p = %.1f  elements per post = %.4g  with t = -ln(1-p): t/(2 pi) exp(pi^2/(3t) - t/12) = %.4g' % (p, 1/P, t/(2*pi)*exp(pi**2/3/t - t/12)))

# T642: 2 M_P c^2 / Delta, with Delta^4 = rho_DE c^2 (hbar c)^3
hb, cc, GN, eV = 1.054572e-34, 2.997925e8, 6.6743e-11, 1.602177e-19
De = (5.3e-10*(hb*cc)**3)**.25; print('T642 Delta = %.3g eV, 2 M_P c^2/Delta = %.3g' % (De/eV, 2*sqrt(hb*cc**5/GN)/De))
# T630: the softness the pinned wave would have, in units 1/(4 pi G)
print('T630 softness x 4 pi G: period c/H_L %.4f, period 2 pi c/H_L %.4f' % (3/(8*pi**2), 1.5))

"""GEOM-047: paths in a steady wind W = H x over flat space, own speed 1 (c = 1).
Travel-time length F(x,y): |y/F - W| = 1. Flag curvature and bending, each two ways."""
from mpmath import mp, mpf, sqrt, matrix, diff, pi, norm
import numpy as np
from scipy.integrate import solve_ivp
mp.dps = 50

def F(H, x, y):
    W = [H*x[0], H*x[1]]
    lam = 1 - W[0]**2 - W[1]**2
    Wy = W[0]*y[0] + W[1]*y[1]
    return (sqrt(lam*(y[0]**2 + y[1]**2) + Wy**2) - Wy)/lam

h = mpf(10)**-9
def d(f, z, i):
    a = list(z); b = list(z); a[i] += h; b[i] -= h
    return (f(a) - f(b))/(2*h)

def spray(H, z):
    """G^i = (1/4) g^il ( [F^2]_{x^k y^l} y^k - [F^2]_{x^l} ), z = (x1,x2,y1,y2)"""
    L = lambda z: F(H, z[:2], z[2:])**2
    g = matrix(2, 2); b = matrix(2, 1)
    for l in range(2):
        Ly = lambda z, l=l: d(L, z, 2 + l)
        for k in range(2):
            g[l, k] = d(Ly, z, 2 + k)/2
            b[l] += d(Ly, z, k)*z[2 + k]
        b[l] -= d(L, z, l)
    s = mp.lu_solve(g, b)
    return [s[0]/4, s[1]/4]

H2 = mpf(10)**-6
def D(f, z, i):
    a = list(z); b = list(z); a[i] += H2; b[i] -= H2
    u, v = f(a), f(b)
    return [(u[0] - v[0])/(2*H2), (u[1] - v[1])/(2*H2)]

def K_full(H, z):
    """trace of the Riemann curvature of the spray over F^2 (two dimensions)"""
    G = lambda z: spray(H, z)
    g0 = G(z); y = z[2:]
    Gy = [D(G, z, 2 + j) for j in range(2)]
    tot = 0
    for k in range(2):
        tot += 2*D(G, z, k)[k]
        Gk = lambda z, k=k: D(G, z, 2 + k)
        for j in range(2):
            tot -= y[j]*D(Gk, z, j)[k]
            tot += 2*g0[j]*D(Gk, z, 2 + j)[k]
            tot -= Gy[j][k]*Gy[k][j]
    return tot/F(H, z[:2], y)**2

def K_straight(H, z):
    """short formula, valid when paths are straight lines: K = (P^2 - P_x y)/F^2, P = F_x y/(2F)"""
    f = lambda z: F(H, z[:2], z[2:])
    P = lambda z: sum(d(f, z, k)*z[2 + k] for k in range(2))/(2*f(z))
    return (P(z)**2 - sum(d(P, z, k)*z[2 + k] for k in range(2)))/f(z)**2

print("A. flag curvature of flat space with wind H x, over H^2 (expected -1/4 = -(2H)^2/16)")
for H, z in [(1, (.3, .2, 1., .4)), (1, (.1, -.6, -.3, 1.)), (.5, (.7, .9, .2, -1.)), (.17, (2., 1., 1., 1.))]:
    H = mpf(H); z = [mpf(t) for t in z]
    print(f"   H={float(H):5.2f}  full {float(K_full(H, z)/H**2):.6f}   short {float(K_straight(H, z)/H**2):.6f}")

print("\nB. bending: least-time paths by Zermelo's steering rule, off a straight line (H = 1)")
def nav(t, s):
    x, y, a = s   # wind (x, y): steering rule a' = sin^2 a v_x + sin a cos a (u_x - v_y) - cos^2 a u_y
    ux, uy, vx, vy = 1., 0., 0., 1.
    return [np.cos(a) + x, np.sin(a) + y,
            np.sin(a)**2*vx + np.sin(a)*np.cos(a)*(ux - vy) - np.cos(a)**2*uy]
for x0, a0 in [((.3, .2), 2.), ((0., -.7), .3), ((.9, 0.), 1.6)]:
    s = solve_ivp(nav, (0, 2), [*x0, a0], rtol=1e-11, atol=1e-12, t_eval=np.linspace(0, 2, 9)).y
    p = s[:2].T; v = p[-1] - p[0]; v /= np.linalg.norm(v)
    off = np.abs((p - p[0]) @ np.array([-v[1], v[0]])).max()
    u = np.array([np.cos(a0), np.sin(a0)]); t = np.linspace(0, 2, 9)[:, None]
    ex = np.exp(t)*(np.array(x0) + u) - u
    print(f"   start {x0}, heading {a0}: largest distance from a straight line {off:.1e}; from the exact path {np.abs(p-ex).max():.1e}")

k = float(sqrt(8*pi/3))
print("\nC. what can be read as a0 (own speed = c): kappa, canonical / alt")
alt = 0.685**.5
for n, q in [("bending at any place", 0), ("speeding up H|v| where wind = own speed, going out", 2),
             ("  the same, going across", 2**.5), ("  the same, going in", 0),
             ("c^2 x root of curvature, stretch s = 2H (right for the metric)", .5),
             ("c^2 x root of curvature, stretch s = H", .25),
             ("c H/16", 1/16), ("s^2 r/16 with s = 2H, r = c/H", .25)]:
    print(f"   {n:64s} a0/(cH) = {q:6.4f}  kappa = {k*q:5.2f} / {k*q*alt:5.2f}")
print("\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.")

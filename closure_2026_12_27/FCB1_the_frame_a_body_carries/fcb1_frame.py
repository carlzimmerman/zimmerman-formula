#!/usr/bin/env python3
"""FCB1, parts A and B: the preferred frame around a moving body, from the action of the covariant modified-inertia paper.

T = c t + pi, U = -c grad pi: the velocity of the frame. Per volume, at leading order (small v/c, weak field, xi = 1):
    L = -(delta c^2/16 pi G) (div U)^2 - (1/2)(1 - mu) rho |v - U|^2,      delta = lambda - 1
U = grad psi:   2A lap^2 psi + div[(1 - mu) rho (v - grad psi)] = 0,       A = delta c^2/(16 pi G)
Eliminating U leaves  L_extra = -(1/2) M (1 - mu) F |v|^2,  F = 1 - (mass average of U along v)/v.
Exits 1 if a check fails. Adopts nothing; kappa = 1/2 is FITTED."""
import sys
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.interpolate import BSpline

bad = []


def check(ok, what):
    print('  [%s] %s' % ('ok' if ok else 'FAIL', what))
    if not ok:
        bad.append(what)


def symbolic():
    print('A1. the functional, by expanding the action')
    x = sp.symbols('x y z')
    e, c, lam, mu, Phi = sp.symbols('epsilon c lambda mu Phi')
    pi = sp.Function('pi')(*x)
    g = [sp.diff(pi, q) for q in x]
    # unit normal of T = c t + eps pi in flat space; K = div n, K_ij = the spatial part of its gradient
    w = sp.sqrt(1-e**2*sum(q*q for q in g))
    n = [-e*q/w for q in g]
    K = sp.series(sum(sp.diff(n[i], x[i]) for i in range(3)), e, 0, 2).removeO().coeff(e, 1)
    Kij = [[sp.series(sp.diff(n[i], x[j]), e, 0, 2).removeO().coeff(e, 1) for j in range(3)] for i in range(3)]
    lap = sum(sp.diff(pi, q, 2) for q in x)
    check(sp.simplify(K+lap) == 0, 'K = -lap pi = (div U)/c')
    dens = sum(Kij[i][j]**2 for i in range(3) for j in range(3))-lam*K**2

    def euler(L):
        out = 0
        for i in range(3):
            for j in range(i, 3):
                d = sp.diff(pi, x[i], x[j])
                out += sp.diff(sp.diff(L, d), x[i], x[j])
        return sp.simplify(sp.expand(out))
    check(sp.simplify(euler(dens)-euler(-(lam-1)*lap**2)) == 0, 'K_ij K_ij - lambda K^2 has the field equation of -(lambda - 1) K^2')
    check(euler(dens.subs(lam, 1)) == 0, 'at lambda = 1 the frame term vanishes: general relativity has no frame')
    v = sp.symbols('v1:4')
    U = sp.symbols('U1:4')
    k = sp.symbols('k', positive=True)                              # order counting: v, U ~ k; Phi ~ k^2
    vv, uu, uv = sum(a*a for a in v), sum(a*a for a in U), sum(a*b for a, b in zip(v, U))
    dtau = sp.sqrt(1+2*k**2*Phi/c**2-k**2*vv/c**2)
    dT = (1+k**2*Phi/c**2)*(1-k**2*uv/c**2)/sp.sqrt(1-k**2*uu/c**2)     # -n_mu dx^mu / (c dt), with the lapse of the static field
    Lm = sp.series(-c**2*(mu*dtau+(1-mu)*dT), k, 0, 3).removeO()
    want = -c**2+k**2*(vv/2-Phi-(1-mu)*(vv-2*uv+uu)/2)
    check(sp.simplify(sp.expand(Lm-want)) == 0, 'matter: L = v^2/2 - Phi - (1 - mu)|v - U|^2/2, so a body at rest in the frame feels none of the law')

    print('A2. the exact ball (R = v = 1; p^2 = 6 X, X = (1 - mu) G M/(R c^2 delta))')
    r, p = sp.symbols('r p', positive=True)
    i1 = (p*r*sp.cosh(p*r)-sp.sinh(p*r))/(p*r)**2
    c1, c2, a, b = sp.symbols('c1 c2 a b')
    L1 = lambda f: sp.diff(f, r, 2)+2*sp.diff(f, r)/r-2*f/r**2         # the Laplacian on f(r) cos(theta)
    inn, out = c1*r+c2*i1, a+b/r**2
    check(sp.simplify(L1(L1(inn))-p**2*L1(inn)) == 0 and sp.simplify(L1(L1(out))) == 0, 'inside: lap^2 psi = p^2 lap psi; outside: lap^2 psi = 0, and U falls off as 1/r')
    at = lambda f: f.subs(r, 1)
    eqs = [at(inn-out), at(sp.diff(inn-out, r)), at(L1(inn)-L1(out)), at(sp.diff(L1(inn), r)+p**2*(1-sp.diff(inn, r))-sp.diff(L1(out), r))]
    s = sp.solve(eqs, (c1, c2, a, b), dict=True)[0]
    F = sp.simplify((1-(a+b)).subs(s).rewrite(sp.exp))
    t = sp.tanh(p)
    G = sp.simplify((1-(a+b)).subs(s))
    weak = sp.series(sp.simplify(G.rewrite(sp.exp)), p, 0, 6).removeO()
    print('    F = %s' % sp.simplify(sp.expand(sp.numer(sp.together(G)))/sp.expand(sp.denom(sp.together(G)))))
    check(sp.simplify(weak.coeff(p, 0)-1) == 0 and sp.simplify(weak.coeff(p, 2)+sp.Rational(2, 15)) == 0, 'weak: F = 1 - (2/15) p^2 = 1 - (4/5) X')
    check(abs(float((F*p**2/9).subs(p, sp.Integer(4000)))-1) < 1e-2, 'strong: F -> 9/p^2 = 3/(2X), the rigid ball, whose field is that of Stokes: U = (3/4)(R/r)(v + r(r.v)) + ...')
    return sp.lambdify(p, F, 'mpmath')


def polytrope(n=3.):
    f = lambda x, y: [y[1], -max(y[0], 0)**n-2*y[1]/x]
    ev = lambda x, y: y[0]
    ev.terminal = True
    s = solve_ivp(f, (1e-6, 20), [1, 0], events=ev, rtol=1e-11, atol=1e-13, dense_output=True)
    x1 = s.t_events[0][0]
    m = -x1**2*s.y_events[0][0][1]
    return lambda r: np.maximum(s.sol(np.maximum(r*x1, 1e-6))[0], 0)**n*x1**3/(4*np.pi*m)      # total mass 1 inside r = 1


class Body:
    """the minimum of the energy for any round density, by splines; outside the body psi = a + b/r^2 exactly"""
    def __init__(self, rho, cells=160, crowd=1.):                  # crowd > 1: finer cells towards the surface
        u = 1-(1-np.linspace(0, 1, cells+1))**crowd
        kn = np.r_[[0]*4, u, [1]*4]
        N = len(kn)-5
        gx, gw = np.polynomial.legendre.leggauss(6)
        r = (.5*(u[:-1, None]+u[1:, None])+.5*(u[1:]-u[:-1])[:, None]*gx).ravel()
        w = (.5*(u[1:]-u[:-1])[:, None]*gw).ravel()
        B = [BSpline(kn, np.eye(N), 4).derivative(k) if k else BSpline(kn, np.eye(N), 4) for k in range(3)]
        f, f1, f2 = [b(r)[:, 1:] for b in B]                       # psi(0) = 0
        lap = f2+2*f1/r[:, None]-2*f/r[:, None]**2
        end = B[0](1.)[1:]+B[1](1.)[1:]/2                           # a = psi(1) + psi'(1)/2
        self.end = end
        self.K = 4*np.pi/3*((lap*(w*r*r)[:, None]).T.dot(lap)+4*np.outer(end, end))
        d = 4*np.pi*w*r*r*rho(r)
        t = f/r[:, None]
        self.M = (f1*(d/3)[:, None]).T.dot(f1)+(t*(2*d/3)[:, None]).T.dot(t)
        self.b = (f1*(d/3)[:, None]).sum(0)+(t*(2*d/3)[:, None]).sum(0)
        self.mass = d.sum()
        # twice the binding energy for G M^2/R = 1
        m = np.cumsum(d)-d/2
        self.bind = (m*d/r).sum()

    def F(self, X):                                                # 2A = 1/(8 pi X) when (1 - mu) M = R = 1; F is the least energy
        def one(x):
            Q = self.K/(8*np.pi*x)+self.M
            if x < 3:
                return 1-self.b.dot(np.linalg.solve(Q, self.b))
            return 1.5/x-self.end.dot(np.linalg.solve(Q, self.end))/x**2        # the same about a rigidly carried frame, psi = r + phi: no loss of digits
        return np.array([one(x) for x in np.atleast_1d(X)])


def gravity_alone():
    print('B. without the matter coupling (mu = 1): what the metric alone does to the frame')
    d, eta, k, G, rho, rd, al, ze, zd, B = sp.symbols('delta eta k G rho rhodot alpha zeta zetadot B')
    lam = 1+d
    S = (2*(1-3*lam)*k**2*zd*B+(1-lam)*k**4*B**2+2*k**2*ze**2+4*k**2*al*ze+eta*k**2*al**2)/(16*sp.pi*G)-rho*al+rd*B     # the paper's Sec. 4 action with a slowly moving source
    s = sp.solve([sp.diff(S, al), sp.diff(S, ze)], (al, ze), dict=True)[0]
    B0 = sp.solve(sp.diff(S, B).subs(rd, sp.solve(sp.Eq(zd, s[ze].subs(rho, rd)), rd)[0]), B)[0]
    check(sp.simplify(B0*k**2/zd+(3+eta/d)) == 0, 'div U = (3 + eta/delta) v.grad(G M/(r c^2)): the constraints of the paper\'s Sec. 4 with a moving mass')
    r, th = sp.symbols('r theta', positive=True)
    s_, m = sp.symbols('s m', positive=True)
    psi = (3+s_)*m/2*sp.cos(th)
    lap = sp.diff(r**2*sp.diff(psi, r), r)/r**2+sp.diff(sp.sin(th)*sp.diff(psi, th), th)/(r**2*sp.sin(th))
    check(sp.simplify(lap+(3+s_)*m*sp.cos(th)/r**2) == 0, 'outside: U = ((3 + eta/delta)/2) (G M/(r c^2)) (v - r(r.v)), at most 2 G M/(r c^2) of the speed, as the paper needs delta >= eta')
    # what the body's own rods and clocks see at its centre, in units of |Phi|/c^2: this part (a third of the divergence), the ordinary
    # dragging of space (the part of 4 Phi v without divergence: two thirds of it) and the factor 1 - 2 Phi/c^2 between coordinate and local speed
    check(sp.simplify((3+s_)/3+4*sp.Rational(2, 3)-2-(sp.Rational(5, 3)+s_/3)) == 0, 'at the centre, by local rods and clocks: 5/3 + eta/(3 delta) times |Phi|/c^2, as the second derivation finds')
    print('    mean over a star-like body: (5/3 + eta/(3 delta)) 2 E_bind/(M c^2), at most %.1e of the Sun\'s speed' % (2*2*1.5*2.12e-6))


if __name__ == '__main__':
    Fex = symbolic()
    print('A3. the same by a numerical minimum of the energy, and a star-like density')
    import mpmath as mp
    mp.mp.dps = 60
    X = np.array([1e-3, .1, 1, 10, 100, 1000.])
    ball, star = Body(lambda r: 0*r+3/(4*np.pi)), Body(polytrope(3.))
    ex = np.array([float(Fex(mp.sqrt(6*mp.mpf(x)))) for x in X])
    nb, ns = ball.F(X), star.F(X)
    check(np.abs(nb/ex-1).max() < 1e-3, 'uniform ball: numerical and exact F agree to %.0e' % np.abs(nb/ex-1).max())
    check(abs(star.mass-1) < 1e-6 and abs(star.bind-1.5) < 1e-4 and abs(ball.bind-.6) < 1e-4, 'binding energies: %.4f (ball, 3/5) and %.4f (polytrope n = 3, 3/2) of G M^2/R' % (ball.bind, star.bind))
    for nm, b, f in (('ball', ball, nb), ('polytrope', star, ns)):
        check(abs((1-f[0])/(4/3*b.bind*X[0])-1) < 5e-3, 'weak carrying, %s: 1 - F = (4/3)(1 - mu)(binding energy)/(M c^2 delta) to %.0e' % (nm, abs((1-f[0])/(4/3*b.bind*X[0])-1)))
    print('    X        F ball     1/(1 + L)   F polytrope  1/(1 + L)      L = (4/3)(1 - mu) E_bind/(M c^2 delta)')
    for x, e, q in zip(X, ex, ns):
        print('    %-7g  %.4g   %.4g   %.4g   %.4g' % (x, e, 1/(1+.8*x), q, 1/(1+2*x)))
    rat = np.r_[ex*(1+.8*X), ns*(1+2*X)]
    check(rat.min() > .8 and rat.max() < 2.5, 'F = 1/(1 + L) holds to a factor %.2f to %.2f from L = 0.001 to 2000' % (rat.min(), rat.max()))
    for nm, b in (('ball', ball), ('polytrope', star)):
        x = 3.
        Q = b.K/(8*np.pi*x)+b.M
        u, w = 1-b.b.dot(np.linalg.solve(Q, b.b)), 1.5/x-b.end.dot(np.linalg.solve(Q, b.end))/x**2
        check(abs(u/w-1) < 1e-8, 'the two ways of writing the least energy agree at X = 3, %s: %.8f and %.8f' % (nm, u, w))
    gravity_alone()
    print('\nFAILED: %d' % len(bad) if bad else '\nALL CHECKS PASS')
    sys.exit(1 if bad else 0)

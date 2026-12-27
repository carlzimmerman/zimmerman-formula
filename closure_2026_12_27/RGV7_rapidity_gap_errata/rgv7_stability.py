#!/usr/bin/env python3
"""RGV7, part 2 of 3: the stability section (paper section 9) of zenodo.21853543, version 6.

A. the paper's own quadratic Lagrangian in exact arithmetic: the "growing mode" 9.8e-5 Omega is rounding
B. the full second-order Lagrangian, derived from L = (1/2) mu(|a|/a0) v^2 - Phi: the term with mu'' put back
C. that term is not suppressed at orbital frequencies
D. the runaway in the equation of motion itself, integrated with no linearisation
E. Ostrogradsky: the energy of the short-memory Lagrangian is not bounded below

Units Omega = R = v = 1, so a0 = 1/Y. Exits 1 if a check fails. Information only; adopts nothing.
"""
import os
import sys
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

bad = []


def check(ok, what):
    print('  [%s] %s' % ('ok' if ok else 'FAIL', what))
    if not ok:
        bad.append(what)


t, p, s, eps = sp.symbols('t p s epsilon')
m0, m1, m2, Y, k = sp.symbols('mu0 mu1 mu2 Y kappa')          # mu, mu', mu'' at Y; k = Phi''(R)
xi, et = sp.Function('xi')(t), sp.Function('eta')(t)
gb = m0+Y*m1/2                                                # g_bar/g_obs on the circle, paper eq (12)


def el(L, q):
    return sp.expand(L.diff(q)-L.diff(q.diff(t)).diff(t)+L.diff(q.diff(t, 2)).diff(t, 2))


def det(L, form=None):
    M = sp.zeros(2, 2)
    for i, a in enumerate((xi, et)):
        e = el(sp.expand(L), a)
        for j, q in enumerate((xi, et)):
            r = e
            for n in (4, 3, 2, 1):
                c = r.coeff(q.diff(t, n))
                M[i, j] += c*p**n
                r = sp.expand(r-c*q.diff(t, n))
            M[i, j] += r.coeff(q)
    return sp.factor(sp.expand(M.det()))


# full nonlinear Lagrangian in rotating components, expanded to second order
X, Z = 1+eps*xi, eps*et
vx, vy = X.diff(t)-Z, Z.diff(t)+X
ax, ay = vx.diff(t)-vy, vy.diff(t)+vx


def tr(e):
    e = sp.expand(e)
    return sum(e.coeff(eps, i)*eps**i for i in range(3))


d = tr(ax**2+ay**2-1)
da = tr(d/2-d**2/8)*Y
rr = tr(2*eps*xi+eps**2*(xi**2+et**2))
dr = tr(rr/2-rr**2/8)
Lfull = tr((m0+m1*da+m2*tr(da**2)/2)*(vx**2+vy**2)/2-gb*dr-k*tr(dr**2)/2)
L1, L2 = Lfull.coeff(eps, 1), Lfull.coeff(eps, 2)
print('A. exact arithmetic')
check(sp.simplify(el(L1, xi)) == 0 and sp.simplify(el(L1, et)) == 0, 'the circle solves the equations with g_bar = g_obs [mu + (Y/2) mu\']')
D = det(L2)
newton = sp.factor(D.subs({m0: 1, m1: 0, m2: 0}))
check(sp.expand(newton.subs(k, -2)-p**2*(p**2+1)) == 0 and sp.expand(newton.subs(k, -1)-p**2*(p**2+2)) == 0,
      'control, mu = 1: Kepler gives p = i Omega, a flat curve i sqrt(2) Omega')
pt = {k: -2*gb}
deep = sp.factor(D.subs(pt).subs({m0: Y, m1: 1, m2: 0}))
check(sp.simplify(deep-sp.Rational(3, 2)*Y**2*p**4*(p**2+6)) == 0, 'deep MOND, point mass: det = %s, so |p| = sqrt(6) Omega and nothing grows' % deep)

mu = sp.sqrt((-1+sp.sqrt(1+4*Y**4))/2)/Y
dm = [mu, mu.diff(Y), mu.diff(Y, 2)]


def roots(DD, y, digits=60):
    y = sp.Rational(y)
    vals = {a: sp.N(b.subs(Y, y), digits) for a, b in zip((m0, m1, m2), dm)}
    q = sp.Poly(sp.expand(sp.cancel(DD/p**2)).subs(p, sp.sqrt(s)).subs(vals).subs(Y, y), s)
    cs = [c if abs(c) > sp.Float(10)**(-digits+12) else 0 for c in q.all_coeffs()]
    return [complex(sp.sqrt(z)) for z in sp.Poly(cs, s).nroots(n=30, maxsteps=500)]


Dpaper = D.subs(pt).subs(m2, 0)                               # the paper's section 9: longitudinal term off
for y in ('1/20', '1/5', '1/2', '1'):
    g = max(abs(z.real) for z in roots(Dpaper, y))
    check(g < 1e-12, 'longitudinal term off, as in the paper, Y = %s: largest growth rate %.1e Omega' % (y, g))
sq0 = sp.expand(sp.cancel(Dpaper/p**2)).subs(p, 0)
check(sp.expand(sq0-(m0-Y*m1)**2) == 0, 'and the lowest coefficient is the square (mu - Y mu\')^2, which cannot give growth')
# where the published 9.8e-5 comes from: the published script's own two functions, fed as it feeds them
here = os.path.dirname(os.path.abspath(__file__))
name = 'mi_ghost_rotframe_verdict_2026.py'            # beside this file in the deposit, else in the repository
beside = os.path.join(here, name)
src = open(beside if os.path.exists(beside) else os.path.join(here, '..', '..', 'real_research', 'reviews', name)).read()
ns = {'sp': sp, 't': t, 'xi': xi, 'eta': et}
exec(src[src.index('def build_L'):src.index('p = sp.symbols("p")')], ns)
y0 = sp.Float('0.05')
mv, mp_ = float(sp.N(mu.subs(Y, y0))), float(sp.N(mu.diff(Y).subs(Y, y0)))
me = mv+0.05*mp_/2
dt_, _ = ns['char_poly'](ns['build_L'](mv, -2*me, mp_*0.05/2, 0.0, mp_*0.05, mueff_v=me), p)
co = [sp.nsimplify(c, rational=True) for c in sp.Poly(sp.expand(sp.numer(sp.together(dt_))), p).all_coeffs()]


def grow(cs):
    return max(abs(complex(z).real) for z in sp.Poly(cs, p).nroots(n=60, maxsteps=1000))


as_pub, fixed = grow(co), grow(co[:-1]+[0])
print('    published script at Y = 0.05: last coefficient %.1e (rotation symmetry makes it exactly 0)' % float(co[-1]))
check(co[-1] != 0 and abs(as_pub/9.803e-5-1) < 1e-3, 'with that rounding residue: growth %.3e Omega, the published number' % as_pub)
check(fixed < 1e-7, 'with the residue set to 0: growth %.1e Omega' % fixed)

print('B. the term with mu\'\' put back')
Dp = sp.Poly(sp.expand(sp.cancel(D.subs(pt)/p**2)).subs(p, sp.sqrt(s)), s)
lead, const = sp.factor(Dp.LC()), sp.expand(Dp.coeff_monomial(1))
check(sp.simplify(lead-Y**3*m1*m2/4) == 0, 'leading coefficient %s: negative wherever mu\' > 0 and mu\'\' < 0' % lead)
sq = sp.expand((m0-Y*m1)**2-Y**2*m2*(Y*m1+5*m0)/2)
check(sp.expand(const-sq) == 0, 'constant = (mu - Y mu\')^2 - (Y^2/2) mu\'\' (Y mu\' + 5 mu): positive there. One sign change or three: a real growing root, for ANY such mu')
Dflat = sp.Poly(sp.expand(sp.cancel(D.subs(k, -gb)/p**2)).subs(p, sp.sqrt(s)), s)
cf = sp.expand(Dflat.coeff_monomial(1)-(sp.Rational(7, 2)*Y**2*m1**2+sp.Rational(7, 2)*Y*m0*m1+2*m0**2-Y**2*m2*(m0-Y*m1)/2))
check(cf == 0, 'same for g_bar falling as 1/r (needs mu >= Y mu\', true for a concave mu with mu(0) = 0)')
rate = {}
for y in ('1/20', '1/5', '1/2', '1', '3', '10'):
    rate[y] = max(abs(z.real) for z in roots(D.subs(pt), y))
    print('    Y = %-5s growth %8.3f Omega, one e-fold in %.4f orbit' % (y, rate[y], 1/rate[y]/2/np.pi))
check(2 < min(rate.values()) < 3, 'slowest growth in the scan is %.2f Omega, near Y = 1' % min(rate.values()))

print('C. is that term suppressed? the paper\'s factor is 1/(1 + omega^2 lambda^2/4)^2, for real p: 1/(1 - p^2 lambda^2/4)^2')
for who, x in (('paper lambda 3.2e4 yr, Milky Way', 8.9e-4), ('inner disc', 3.2e-3)):
    b = (rate['1']*x)**2/4
    check(b < 1e-4, '%s: departs from 1 by %.1e at p = %.2f Omega; the pole at 2/lambda = %.0f Omega is far away' % (who, 2*b, rate['1'], 2/x))

print('D. equation (9) integrated directly')
mun, mu1n, mu2n = (sp.lambdify(Y, b) for b in dm)


def orbit(Y0, amp, T, ts):
    a0, g = 1/Y0, mun(Y0)+Y0*mu1n(Y0)/2

    def acc(q, v):
        qn, yy = np.hypot(*q), Y0
        for _ in range(60):
            st = (mu1n(yy)-2*a0*qn/(v@v))/mu2n(yy)
            yy -= st
            if abs(st) < 1e-15*Y0:
                break
        return yy*a0*q/qn, yy

    def rhs(_, z):
        x, v, q, r = z[:2], z[2:4], z[4:6], z[6:8]
        a, yy = acc(q, v)
        return np.r_[v, a, r+mun(yy)*v, g*x/np.hypot(*x)**3]
    b = mu1n(Y0)/(2*a0)
    z0 = np.array([1+amp, 0, 0, 1, -b, 0, 0, -b-mun(Y0)])
    return solve_ivp(rhs, (0, T), z0, t_eval=ts, rtol=1e-13, atol=1e-15, method='DOP853').y[:2]


for y in ('1/2', '1', '3'):
    r = rate[y]
    T = 17/r
    ts = np.linspace(0, T, 241)
    # +amp minus -amp: even orders and the drift of the unperturbed run cancel. The rate is read off with no model.
    A, B = orbit(float(sp.Rational(y)), 1e-10, T, ts), orbit(float(sp.Rational(y)), -1e-10, T, ts)
    dd = np.hypot(*(A-B))
    n = ts > .65*T
    got = np.polyfit(ts[n], np.log(dd[n]), 1)[0]
    check(abs(got/r-1) < .01 and dd[-1] < .02, 'Y = %-4s growth read off the orbit %.3f Omega, predicted %.3f; the shift grew %.1e-fold in %.2f orbit'
          % (y, got, r, dd[-1]/dd[0], T/2/np.pi))
xs = np.linspace(0, 6*np.pi, 200)


def kepler(amp):
    g = lambda _, z: np.r_[z[2:], -z[:2]/np.hypot(*z[:2])**3]
    return solve_ivp(g, (0, xs[-1]), [1+amp, 0, 0, 1], t_eval=xs, rtol=1e-13, atol=1e-15, method='DOP853').y[:2]


kd = np.hypot(*(kepler(1e-10)-kepler(-1e-10)))
check(kd[-1]/kd[0] < 100, 'control, mu = 1: over three orbits the same shift grows only %.0f-fold (it drifts, it does not run away)' % (kd[-1]/kd[0]))
print('E. Ostrogradsky: the energy of L = (1/2) v^2 mu(|a|/a0) - Phi, two dimensions')
q1, q2, u1, u2, b1, b2, j1, j2, A0 = sp.symbols('q1 q2 u1 u2 b1 b2 j1 j2 A0', real=True)
mf, Ph = sp.Function('m'), sp.Function('Phi')
Lm = lambda f: (u1**2+u2**2)/2*f(sp.sqrt(b1**2+b2**2)/A0)-Ph(q1, q2)
d_dt = lambda f: sum(sp.diff(f, z)*w for z, w in ((q1, u1), (q2, u2), (u1, b1), (u2, b2), (b1, j1), (b2, j2)))
energy = lambda L_: (u1*(sp.diff(L_, u1)-d_dt(sp.diff(L_, b1)))+u2*(sp.diff(L_, u2)-d_dt(sp.diff(L_, b2)))
                     + b1*sp.diff(L_, b1)+b2*sp.diff(L_, b2)-L_)
f_ = lambda z: z/sp.sqrt(1+z**2)                       # a sample mu with mu' > 0, mu'' < 0
H = energy(Lm(f_))
num = {u1: sp.Rational(3, 10), u2: 1, b1: -1, b2: sp.Rational(1, 5), A0: 1}
Hn = sp.expand(H.subs(num).doit())
lin = [sp.N(sp.diff(Hn, z)) for z in (j1, j2)]
hess = sp.hessian(Lm(f_), (b1, b2)).subs(num).doit()
check(all(sp.simplify(sp.diff(H, x_, y_)) == 0 for x_, y_ in ((j1, j1), (j1, j2), (j2, j2))) and min(map(abs, lin)) > 1e-3
      and abs(sp.N(hess.det())) > 1e-3, 'the Lagrangian is not degenerate and its energy is linear in the rate of change of a, '
      'slopes (%.3f, %.3f): unbounded below' % tuple(lin))
check(sp.simplify(energy(Lm(lambda z: sp.Rational(1, 3)))-((u1**2+u2**2)/6+Ph(q1, q2))) == 0,
      'control: for constant mu the energy is (1/2) mu v^2 + Phi, bounded below as eq (18) says')
print('\nFAILED: %d' % len(bad) if bad else '\nALL CHECKS PASS')
sys.exit(1 if bad else 0)

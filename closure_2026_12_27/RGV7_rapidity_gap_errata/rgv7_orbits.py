#!/usr/bin/env python3
"""RGV7, part 1 of 3: checks behind the errata of the rapidity-gap paper (version 7; they correct version 6, zenodo.21853543).

A. the circular balance (paper eq 12) is Milgrom 1994 eq (57); the tail cancellation (eq 15) follows from it
B. the cancellation holds on exact circles only: perihelion drift on real orbits, short and long memory
C. what is left of the bound on the memory time lambda (paper eq 23)
D. a galaxy that moves through the preferred frame

Both a0 footings, never pooled. Exits 1 if a check fails; controls must fail where they should.
Information only; adopts nothing; kappa = 1/2 is FITTED.
"""
import sys
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

bad = []


def check(ok, what):
    print('  [%s] %s' % ('ok' if ok else 'FAIL', what))
    if not ok:
        bad.append(what)


FOOT = (('canonical', 9.3619e-11), ('alt', 1.1279e-10))
C, YR, ASC, AU = 299792458., 3.15576e7, 206264.806, 1.495978707e11
# period yr, eccentricity, INPOP10a supplementary perihelion advance (centre, half-width) in mas/cy
# (Fienga et al. 2011, arXiv:1108.5546, Table 5)
PLANETS = (('Mercury', .24085, .2056, .4, .6), ('Earth', 1.0, .0167, -.2, .9),
           ('Mars', 1.8808, .0934, -.04, .15), ('Saturn', 29.457, .0539, .15, .65))
speed = lambda P: 2*np.pi*AU/YR*P**(-1/3)                 # sqrt(GM/a), what the averaged formula needs (not the mean speed)

print('A. circular balance and tail cancellation')
Y, al, R, Om, a0, V = sp.symbols('Y alpha R Omega a0 V', positive=True)
lam = sp.Function('lam')
L = sp.Rational(1, 2)*(Om*R)**2*lam(Om**2*R/a0)
got = sp.simplify((sp.diff(L, R)/(Om**2*R)).doit().subs(R, Y*a0/Om**2).doit())
milgrom = lam(Y)+Y/2*sp.diff(lam(Y), Y)
test = lambda e: sp.simplify(e.subs(lam, sp.Lambda(Y, Y/(1+Y)+Y**2/(3+Y**3))).doit())
check(sp.simplify(test(got)-test(milgrom)) == 0, 'varying R at fixed Omega gives lambda + (x/2) lambda\' : Milgrom 1994 eq (57)')
m = 1-Y**(-al)/(2*al)
res = sp.simplify((1-(m+Y/2*sp.diff(m, Y)))*Y**al)
check(sp.simplify(res-(2-al)/(4*al)) == 0, 'tail Y^-alpha/(2 alpha) leaves (2-alpha)/(4 alpha) Y^-alpha; zero at alpha = 2')
tail = sp.simplify(-sp.Rational(1, 8)*(Om*R)**2*a0**2/(Om**2*R)**2)
check(sp.diff(tail, R) == 0, 'reason: at alpha = 2 the tail of L on a circle is %s, with no R in it' % tail)

print('B. real orbits: secular perihelion drift of the tail dL = -(1/8) v^2/Theta^2')


def grid(ec, N):
    E = 2*np.pi*(np.arange(N)+.5)/N
    r = 1-ec*np.cos(E)
    return E, r, r/N


def f_short(ec, N=2000):
    E, r, w = grid(ec, N)
    return (w*(2/r-1)*r**4).sum()


def f_long(ec, N=1000):
    E, r, w = grid(ec, N)
    vx, vy = -np.sin(E)/r, np.sqrt(1-ec**2)*np.cos(E)/r
    th = (np.hypot(vx[:, None]-vx[None], vy[:, None]-vy[None])*w[None]).sum(1)
    return (w*(vx**2+vy**2)/th**2).sum()


def drift(f, ec, h=1e-3):          # (d omega/dt)/n for <dL> = -(1/8) f(e), units n = A = 1
    return -np.sqrt(1-ec**2)/ec*(f(ec+h)-f(ec-h))/(2*h)/8


d0 = drift(f_short, .01)
check(abs(d0+.25) < 1e-3, 'short memory, e -> 0: drift/n = %.4f / Theta^2, that is -(9/16)(a0/g)^2 with M1 = (2/3) c/a0; a cancellation would give 0' % d0)


def rhs(t, y, eps, pw):
    x, v = y[:2], y[2:]
    r = np.hypot(*x)
    M = 1-eps*r**pw/4
    F = -x/r**3-eps*pw/8*(v@v)*r**(pw-2)*x
    return np.r_[v, (F+eps*pw/4*r**(pw-2)*(x@v)*v)/M]


def direct(ec, eps, pw=4, n=20):
    ev = lambda t, y, *a: y[0]*y[2]+y[1]*y[3]
    ev.direction = 1
    ang = []
    for e in (eps, 0.):
        s = solve_ivp(rhs, (0, 2*np.pi*n), [1-ec, 0, 0, np.sqrt((1+ec)/(1-ec))], args=(e, pw), events=ev,
                      rtol=1e-12, atol=1e-13, method='DOP853')
        z = s.y_events[0][1:]
        an = np.unwrap(np.arctan2(z[:, 1], z[:, 0]))
        ang.append(np.polyfit(np.arange(len(an)), an, 1)[0]/(2*np.pi))
    return (ang[0]-ang[1])/eps


for ec in (.0934, .2056):
    a, b = direct(ec, 1e-4), drift(f_short, ec)
    check(abs(a-b) < 2e-3, 'e = %.4f: orbit integrated directly %.4f, averaged formula %.4f' % (ec, a, b))
check(abs(f_long(1e-9)-np.pi**2/16) < 1e-4, 'long memory on a circle returns the paper\'s own Theta = (4N/pi) v/c')
f2 = (f_long(.05)-f_long(1e-9))/.05**2
check(abs(f2+.2057) < 1e-3, 'long memory: f(e) = pi^2/16 %+.4f e^2; a cancellation on all orbits needs 0' % f2)
inv2 = lambda ec: -8/np.sqrt(1-ec**2)                     # <dL> = <1/r^2>: the extra potential -1/r^2, solved exactly
check(abs(drift(inv2, .2056)*(1-.2056**2)-1) < 1e-5, 'control: the same formula gives the exact turn 1/(1-e^2) of an extra potential -1/r^2')

print('C. memory time lambda: drift scales as lambda^2')
LAM6 = 3.2e4
for foot, a in FOOT:
    M1 = (2/3)*C/a
    lims = []
    for nm, P, ec, c0, dc in PLANETS:
        v = speed(P)
        k = (C*LAM6*YR/M1/v)**2*2*np.pi*100/P*ASC*1e3
        r = drift(f_long, ec)*k                              # mas/cy at the paper's lambda
        top = (c0+2*dc) if r > 0 else abs(c0-2*dc)           # two half-widths, on the side of the drift
        lims.append((LAM6*np.sqrt(top/abs(r)), nm, r/1e3, P))
        print('    %-9s %-8s at 3.2e4 yr %6.1f arcsec/cy; allowed %.2f mas/cy -> lambda < %5.1f yr' % (foot, nm, r/1e3, top, lims[-1][0]))
    lo = min(lims)
    want = {'canonical': (46.7, 239), 'alt': (38.8, 348)}[foot]     # the second reader's values, found independently
    check(lo[1] == 'Mars' and abs(lo[0]/want[0]-1) < .01, '%s: tightest is %s, lambda < %.1f yr, N > %.3e (paper: 3.2e4 yr, 2.1e6)' % (foot, lo[1], lo[0], M1/(lo[0]*YR)))
    check(abs(lims[0][2]/want[1]-1) < .01, '%s: at the paper\'s bound Mercury would drift %.0f arcsec per century' % (foot, lims[0][2]))
    x = 2*np.pi*lo[0]/lo[3]
    check(x > 10, '%s: long-memory branch applies there, lambda*Omega = %.0f' % (foot, x))
    gE = 29780.*2*np.pi/YR
    print('    %-9s short memory, Earth, with M1 = (2/3) c/a0: %.1e mas/cy (not a conflict, Sun at rest)' % (foot, 9/16*(a/gE)**2*2*np.pi*100*ASC*1e3))

print('D. a galaxy moving at V through the preferred frame, speeds v measured inside it')
muF = sp.Function('mu')
Lav = sp.Rational(1, 2)*muF(Om**2*R/a0)*(V**2+(Om*R)**2)     # orbit average: the cross term 2 V.v averages to zero
bal = sp.diff(Lav, R)/(Om**2*R)
deep = sp.simplify(bal.subs(muF, sp.Lambda(Y, Y)).doit()/(Om**2*R/a0))
vv = sp.symbols('v', positive=True)
deep = sp.simplify(deep.subs(Om, vv/R))
check(sp.simplify(deep-(sp.Rational(3, 2)+V**2/(2*vv**2))) == 0, 'averaged action, deep MOND: g_bar = (g_obs^2/a0) (3/2 + V^2/2v^2)')
t, p = sp.symbols('t phi', real=True)
m0, m1 = sp.symbols('m0 m1')
rh = sp.Matrix([sp.cos(Om*t), sp.sin(Om*t)])
w = V*sp.Matrix([sp.cos(p), sp.sin(p)])+Om*R*rh.diff(t)/Om
F = m0*w.diff(t)-(m1/(2*a0)*w.dot(w)*(-rh)).diff(t, 2)       # paper eq (9)
avg = lambda q: sp.simplify(sp.integrate(sp.expand(sp.expand_trig(sp.expand(q))), (t, 0, 2*sp.pi/Om))*Om/(2*sp.pi))
rad = -F.dot(rh)
mean = avg(rad)
want = Om**2*R*m0+m1/(2*a0)*(V**2+(Om*R)**2)*Om**2
check(sp.simplify(mean-want) == 0, 'paper eq (9) gives the same mean balance: mu + (Y/2) mu\' (1 + V^2/v^2)')
rms = sp.sqrt(avg(sp.expand((rad-mean)**2)))/(Om**2*R)
rms = sp.simplify(rms.subs({m1: 1, a0: Om**2*R/Y}))
check(sp.simplify(rms/(sp.sqrt(2)*Y*V/(Om*R))-1) == 0, 'and a swinging pull of rms sqrt(2) Y mu\' V/v (V in the disc plane): circles are no longer solutions')
for nm, vr, VV in (('Milky Way', 230, 552), ('spiral', 100, 370), ('dwarf', 50, 370)):
    print('    %-9s v = %3d, V = %3d km/s: a0 read off the curve = %.2f of the intended a0' % (nm, vr, VV, 1.5/(1.5+.5*(VV/vr)**2)))
lo, hi = [np.log(1.5+.5*(370/v)**2)+4*np.log(v) for v in (50, 100)]
s = (hi-lo)/np.log(2)
check(2 < s < 2.6, 'at V = 370 km/s the slope of mass against speed between 50 and 100 km/s is %.2f, not 4' % s)
s0 = (4*np.log(100)-4*np.log(50))/np.log(2)
check(abs(s0-4) < 1e-9, 'control: V = 0 returns slope 4')
print('E. the equations the errata say stand')
vv_, Wn, c_ = .37, 1.3, 1.
gam = 1/np.sqrt(1-vv_**2)
u = lambda ta: gam*np.array([1, -vv_*np.sin(gam*Wn*ta), vv_*np.cos(gam*Wn*ta)])
dot = lambda a, b: -a[0]*b[0]+a[1:]@b[1:]
ok4 = ok5 = True
for sg in (.1, .9, 2.3):
    q = np.sqrt(-dot(u(0), u(sg))-1)
    ok4 &= abs(q-np.sqrt(2)*gam*vv_*abs(np.sin(gam*Wn*sg/2))) < 1e-12
    ok5 &= abs(q-np.sqrt(2)*np.sinh(np.arccosh(-dot(u(0), u(sg)))/2)) < 1e-12
check(ok4 and ok5, 'eqs (3) to (5) on a circle at v = 0.37 c')
# eq (10) on a worldline with changing acceleration, u = (cosh q cosh.., ..) built from a smooth velocity
import mpmath as mp
mp.mp.dps = 40
W = lambda ta: (mp.mpf('.3')*mp.sin(ta)+mp.mpf('.1')*ta, mp.mpf('.2')*mp.cos(2*ta))
U = lambda ta: (mp.sqrt(1+W(ta)[0]**2+W(ta)[1]**2),)+W(ta)
acc = lambda ta: mp.sqrt(sum((1 if i else -1)*mp.diff(lambda z: U(z)[i], ta)**2 for i in range(3)))
gap = lambda ta, h: mp.acosh(U(ta)[0]*U(ta-h)[0]-U(ta)[1]*U(ta-h)[1]-U(ta)[2]*U(ta-h)[2])
e1, e2 = [abs(gap(mp.mpf('.7'), h)-h*acc(mp.mpf('.7')-h/2)) for h in (mp.mpf('.02'), mp.mpf('.01'))]
check(abs(mp.log(e1/e2, 2)-3) < .05, 'eq (10): theta = s |a(midpoint)|/c, error falls as s^%.2f' % float(mp.log(e1/e2, 2)))
ex = []
for h in ('.02', '.002', '.0002'):
    e1, e2 = [abs(gap(mp.mpf('.7'), q)-q*acc(mp.mpf('.7'))) for q in (mp.mpf(h), mp.mpf(h)/2)]
    ex.append(float(mp.log(e1/e2, 2)))
check(abs(ex[2]-2) < .01 and abs(ex[2]-2) < abs(ex[1]-2) < abs(ex[0]-2),
      'control: with |a| at the end point the error falls only as s^2 (exponents %.3f, %.3f, %.4f as s shrinks)' % tuple(ex))
ok8 = True
for x in (.05, 1, 20):
    x = mp.mpf(x)
    T = 2*mp.pi/x
    one = mp.quad(lambda z: mp.e**(-z)*2*mp.sin(x*z/2), [0, T])/(1-mp.e**(-T))
    ok8 &= abs(one-4*x*mp.coth(mp.pi/x)/(4+x**2)) < mp.mpf(10)**-15
check(ok8, 'eq (8) against quadrature at x = 0.05, 1, 20')
mt = sp.sqrt((-1+sp.sqrt(1+4*Y**4))/2)/Y
yn = sp.Rational(7, 10)
check(abs(sp.N(((mt*Y)**4+(mt*Y)**2-Y**4).subs(Y, yn), 30)) < 1e-25, 'eq (14) inverts g_obs^4 = g_bar^4 + a0^2 g_bar^2')
z = sp.symbols('z', positive=True)
g13 = lambda y: 2/y**2*mp.quad(lambda q: q*mp.sqrt((-1+mp.sqrt(1+4*q**4))/2)/q, [0, y])
y_ = mp.mpf('.7')
check(abs(g13(y_)+y_/2*mp.diff(g13, y_)-mp.mpf(str(sp.N(mt.subs(Y, yn), 30)))) < mp.mpf(10)**-12, 'eq (13) solves mu + (Y/2) mu\' = target')
check(abs(np.sqrt(-dot(u(0), u(1e-4))-1)/(gam**2*Wn*vv_*1e-4)-1/np.sqrt(2)) < 1e-3, 'notice 6: the square root of eq (4) is itself first order in |a| s/c')
# a memory of the QUADRATIC -u.u'/c^2 - 1 with the root taken inside mu: same short-memory limit, no arccosh needed
ta, lm = mp.mpf('.7'), mp.mpf('1e-4')
quad = lambda h: mp.fsum((1 if i == 0 else -1)*U(ta)[i]*U(ta-h)[i] for i in range(3))-1
Z = mp.quad(lambda q: mp.e**(-q)*quad(lm*q), [0, 5, 20, 60])                            # <s^2> = 2 lm^2
check(abs(mp.sqrt(Z)/(lm*acc(ta))-1) < 1e-3, 'notice 6: sqrt of the memory average of the quadratic itself is |a| in the short-memory limit')
print('\nFAILED: %d' % len(bad) if bad else '\nALL CHECKS PASS')
sys.exit(1 if bad else 0)

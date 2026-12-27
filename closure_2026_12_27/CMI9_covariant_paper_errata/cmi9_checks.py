#!/usr/bin/env python3
"""CMI9: checks behind the version 9 errata of "A local, generally covariant field theory of modified inertia"
(they correct version 8, zenodo.25452517). Everything here is for the LOCAL theory of that paper: at low speed
L = (1/2) m v^2 mu(chi) - m Phi with (d/dt + M)^2 chi = M^2 (2/3)|a|/a0, M = 2/lambda, which is its Sec. 2 with
a0 = (2/3) c m^2/g. The exact action of the rapidity-gap paper [1] differs from it once the memory is not short against
the orbit; limits derived there (its version 7, zenodo.25696000) do not carry over.

A. the coupled system linearised about a circle: runaway in the plane and out of the plane
B. the balance on a circle has a memory force, which Sec. 6 leaves out; a galaxy that moves through the frame
C. the exponential function of Sec. 10: as the law of rotation curves, or as the function inside the action
D. the planets for any memory time, Sun at rest and Sun moving at 230 km/s
E. an outside field does not drop out

Y = g_obs/a0 everywhere, chi = (2/3) Y on a circle. A second reader (an AI agent, 2026-12-27) found the out-of-plane mode,
the difference between the two theories in part D and a mixed use of chi and Y in the first draft; both parts were redone.
The same reader's second pass: part D leaves out the Sun's own motion, so it decides nothing about the Solar System as a whole.
Both a0 footings, never pooled. Exits 1 if a check fails. Information only; adopts nothing; kappa = 1/2 is FITTED.
"""
import sys
import numpy as np
import sympy as sp
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

bad = []


def check(ok, what):
    print('  [%s] %s' % ('ok' if ok else 'FAIL', what))
    if not ok:
        bad.append(what)


FOOT = (('canonical', 9.3619e-11), ('alt', 1.1279e-10))
AU, YR, MAS, GM = 1.495978707e11, 3.15576e7, 206264806., 1.32712440018e20


# ---- three functions inside the action, each as (mu, dmu/dY, d2mu/dY2) at Y = g_obs/a0
def alpha2(y):                                                 # eq (14) of [1] at chi = (2/3) Y
    x = 2*y/3
    w = np.sqrt(1+4*x**4)
    s = 2*x**4/(1+w)                                           # (w - 1)/2 without cancellation
    m = np.sqrt(s)/x
    s1 = 4*x**3/w                                              # ds/dx
    s2 = 12*x**2/w-32*x**6/w**3
    m1 = s1/(2*np.sqrt(s)*x)-np.sqrt(s)/x**2
    m2 = s2/(2*np.sqrt(s)*x)-s1**2/(4*s**1.5*x)-s1/(np.sqrt(s)*x**2)+2*np.sqrt(s)/x**3
    return m, 2*m1/3, 4*m2/9


def law(x):                                                    # mu = 1 - e^-u at x = u^2/mu, with derivatives in x
    u = brentq(lambda u: u*u/-np.expm1(-u)-x, 1e-12, 10+2*np.sqrt(x)+x)
    e, q = np.exp(-u), -np.expm1(-u)
    x1 = (2*u*q-u*u*e)/q**2
    x2 = (2*q+u*u*e)/q**2-2*e*(2*u*q-u*u*e)/q**3
    return q, e/x1, -e/x1**2-e*x2/x1**3


def exp_inside(y):
    m, m1, m2 = law(2*y/3)
    return m, 2*m1/3, 4*m2/9


def exp_law(y):                                                # eq (13) of [1]: the function whose circular LAW is the exponential
    m, m1, _ = law(y)
    f = 1-2*quad(lambda x: x*(1-law(x)[0]), 0, y, epsabs=1e-11, limit=200)[0]/y**2
    f1 = 2*(m-f)/y
    return f, f1, 2*(m1-f1)/y-2*(m-f)/y**2


FUN = (('alpha = 2 inside the action', alpha2), ('exponential inside the action', exp_inside), ('exponential as the law', exp_law))
for nm, f in FUN:
    a, b, c = f(1.3)
    h = 1e-3
    fd = (f(1.3+h)[0]-f(1.3-h)[0])/(2*h), (f(1.3+h)[0]-2*a+f(1.3-h)[0])/h**2
    check(abs(fd[0]/b-1) < 1e-5 and abs(fd[1]/c-1) < 1e-4, '%s: both derivatives agree with finite differences' % nm)

print('A. chi, costate and orbit together, about a circle in the field of a point mass (Omega = R = 1, a0 = 1/Y)')
# mu is written as a function of y = (3/2) chi, so that y = Y on the circle:  (d/dt + M)^2 y = M^2 |a|/a0
p, M, m0, m1, m2, Y0, k = sp.symbols('p M mu0 mu1 mu2 Y0 k')
t, eps = sp.symbols('t epsilon')
xi, et, ch, om, ze = [sp.Function(n)(t) for n in ('xi', 'eta', 'y', 'w', 'zeta')]
w0 = m1/(2*M**2)
X, Z = 1+eps*xi, eps*et
vx, vy = X.diff(t)-Z, Z.diff(t)+X
ax, ay = vx.diff(t)-vy, vy.diff(t)+vx


def tr(e):
    e = sp.expand(e)
    return sum(e.coeff(eps, i)*eps**i for i in range(3))


d = tr(ax**2+ay**2+(eps*ze.diff(t, 2))**2-1)
absa = 1+tr(d/2-d**2/8)
rr = tr(2*eps*xi+eps**2*(xi**2+et**2))
gb = m0+Y0*m1/2
dr = tr(rr/2-rr**2/8)
pot = gb*dr+k*tr(dr**2)/2+gb*eps**2*ze**2/2                     # k = Phi''(R); a round field pulls back by g_bar/R out of the plane
yy = Y0+eps*ch
L = tr((m0+m1*eps*ch+m2*eps**2*ch**2/2)*(vx**2+vy**2+(eps*ze.diff(t))**2)/2-pot
       - (w0+eps*om)*(yy.diff(t, 2)+2*M*yy.diff(t)+M**2*yy-M**2*Y0*absa))
qs = (xi, et, ch, om, ze)


def el(F, q):
    return sp.expand(F.diff(q)-F.diff(q.diff(t)).diff(t)+F.diff(q.diff(t, 2)).diff(t, 2))


L1, L2 = L.coeff(eps, 1), L.coeff(eps, 2)
check(all(sp.simplify(el(L1, q)) == 0 for q in qs), 'the circle solves every equation, with g_bar = g_obs [mu + (Y/2) dmu/dY]')
Mx = sp.zeros(5, 5)
for i, a in enumerate(qs):
    e = el(L2, a)
    for j, q in enumerate(qs):
        r = e
        for n in (4, 3, 2, 1):
            c = r.coeff(q.diff(t, n))
            Mx[i, j] += c*p**n
            r = sp.expand(r-c*q.diff(t, n))
        Mx[i, j] += r.coeff(q)
check(all(Mx[4, j] == 0 and Mx[j, 4] == 0 for j in range(4)), 'the motion out of the plane separates: neither chi nor the costate is disturbed by it')
Dz = sp.factor(Mx[4, 4])
check(sp.expand(Dz-(p**2+1)*(Y0*m1*p**2-2*m0-Y0*m1)/2) == 0, 'out of the plane: (p^2 + 1)(q p^2 - 2 mu - q)/2 = 0 with q = Y dmu/dY, so one mode grows at Omega sqrt(1 + 2 mu/q) for ANY rising mu and any memory time')
D = sp.Poly(sp.expand(Mx[:4, :4].det(method='berkowitz')), p)
nw = {m0: 1, m1: 0, m2: 0, k: -2}
check(sp.expand(D.as_expr().subs(nw)+p**2*(p**2+1)*(p+M)**2*(p-M)**2) == 0 and sp.expand(Dz.subs(nw)+p**2+1) == 0,
      'control, mu = 1: Kepler, a free chi (p = -M twice) and a free costate (p = +M twice): order 8 in the plane, 10 in all, nothing else')
check(D.degree() == 10 and sp.degree(Dz, p) == 4, 'with mu varying: order %d in the plane, %d in all' % (D.degree(), D.degree()+4))
cof = [sp.lambdify((m0, m1, m2, Y0, M), sp.expand(c.subs(k, -2*gb)), 'mpmath') for c in D.all_coeffs()]


def modes(f, y, lam):
    import mpmath as mp
    mp.mp.dps = 40
    arg = [mp.mpf(z) for z in (*f(y), y, 2/lam)]
    cs = [c(*arg) for c in cof]
    top = max(abs(z) for z in cs)
    while abs(cs[-1]) < top*mp.mpf(10)**-18:
        cs = cs[:-1]
    return [complex(z) for z in sp.Poly([sp.Float(z, 40) for z in cs], p).nroots(n=20, maxsteps=500)]


plane = lambda f, y, lam=8.8e-4: max(z.real for z in modes(f, y, lam))
out_ = lambda f, y: np.sqrt(1+2*f(y)[0]/(y*f(y)[1]))
scan = np.geomspace(.05, 10, 25)
for (nm, f), want in zip(FUN, ((2.86, 1.917, 2.64), (3.39, 2.061, 3.2), (None, None, None))):
    z, z10 = modes(f, 1., 8.8e-4), modes(f, 1., 8.8e-3)
    up, up10 = [[q for q in w_ if q.real > 1e-6] for w_ in (z, z10)]
    fine = [plane(f, y) for y in scan]
    fo = [out_(f, y) for y in scan]
    print('    %-30s at g_obs = a0: %.2f in the plane, %.2f out of it; slowest from 0.05 to 10 a0: %.2f and %.2f' % (nm, up[0].real, out_(f, 1.), min(fine), min(fo)))
    check(len(up) == 1 and len(up10) == 1 and abs(up10[0].real/up[0].real-1) < 1e-3, '%s: one growing mode in the plane, the same for a ten times longer memory (both short against the orbit)' % nm)
    check(min(fine) > 2.6 and min(fo) > np.sqrt(3)-1e-6, '%s: never slower than 2.6 Omega in the plane and 1.7 Omega out of it' % nm)
    if want[0]:
        check(abs(up[0].real/want[0]-1) < .005 and abs(out_(f, 1.)/want[1]-1) < .001, '%s: the second reader\'s own code gave %.2f and %.3f' % (nm, want[0], want[1]))
print('    one e-fold at g_obs = a0: %.3f and %.3f of an orbit in the plane, %.3f and %.3f out of it' % tuple(1/(2*np.pi*z) for z in (plane(alpha2, 1.), plane(exp_inside, 1.), out_(alpha2, 1.), out_(exp_inside, 1.))))


# the tilt again, now with the nonlinear equation of motion in three dimensions (short memory), eq (9) of [1]:
# d/dt[mu v] = -g x/r^3 + d2/dt2[Q], Q = (1/2) v^2 (dmu/dY) a/(|a| a0); state x, v, Q and Q' - mu v
def run3(f, amp, T, ts):
    s0, s1, _ = f(1.)
    g = s0+s1/2

    def rhs(_, z):
        x, v, q, r = z[:3], z[3:6], z[6:9], z[9:]
        qn, y = np.sqrt(q.dot(q)), 1.
        for _ in range(40):                                     # |a| from |Q|
            m, d1, d2_ = f(y)
            st = (d1-2*qn/v.dot(v))/d2_
            y -= st
            if abs(st) < 1e-14:
                break
        return np.r_[v, y*q/qn, r+m*v, g*x/x.dot(x)**1.5]
    z0 = np.array([1, 0, amp, 0, 1, 0, -s1/2, 0, 0, 0, -s1/2-s0, 0])
    return solve_ivp(rhs, (0, T), z0, t_eval=ts, rtol=1e-11, atol=1e-14, method='DOP853').y[2]


for (nm, f), z_ in zip(FUN[:2], (1e-5, 1e-5)):
    b = out_(f, 1.)
    ts = np.linspace(0, 11/b, 80)
    dz = run3(f, z_, ts[-1], ts)-run3(f, -z_, ts[-1], ts)
    n = ts > .6*ts[-1]
    got = np.polyfit(ts[n], np.log(np.abs(dz[n])), 1)[0]
    check(abs(got/b-1) < .01, '%s: a star set %.0e out of the plane, nonlinear orbit: the tilt grows at %.3f Omega, formula %.3f' % (nm, z_, got, b))

print('B. the balance on a circle, and a galaxy that moves')
R_, Om, a0_, B1, V_, v_ = sp.symbols('R Omega a0 B V v', positive=True)
gobs = Om**2*R_
Lc = ((Om*R_)**2+V_**2)/2*(B1*gobs/a0_)                          # deep limit mu = chi = B |a|/a0; orbit average, cross term drops out
bal = sp.simplify(sp.diff(Lc, R_)*a0_/gobs**2)
check(sp.simplify(bal.subs({V_: 0, B1: sp.Rational(2, 3)})-1) == 0, 'varying the action with chi = (2/3) g_obs/a0: g_obs^2 = a0 g_bar, so v^4 = G M a0')
check(sp.simplify(B1*gobs/a0_*gobs*a0_/gobs**2).subs(B1, sp.Rational(2, 3)) == sp.Rational(2, 3), 'mu g_obs = g_bar, as Sec. 6 prints it, with the same chi: g_obs^2 = (3/2) a0 g_bar')
frac = [float(1/bal.subs(B1, sp.Rational(2, 3)).subs(Om, v_/R_).subs({v_: a, V_: b})) for a, b in ((100, 370), (230, 552))]
check(abs(frac[0]-.180) < .001 and abs(frac[1]-.342) < .001, 'deep MOND, moving galaxy: a0 read off the curve is %.2f of a0 (100 and 370 km/s), %.2f (Milky Way, 230 and 552 km/s)' % tuple(frac))
vb = np.sqrt(1.5*GM/(1e4*AU))/1e3
yb = 1.5*GM/(1e4*AU)**2/FOOT[0][1]
big = .5*yb*exp_inside(yb)[1]/exp_inside(yb)[0]*(230/vb)**2
check(big > 1e4, 'a pair of stars 10,000 AU apart (%.2f km/s) that moves at 230 km/s: the term in V^2 is %.0e times the pair\'s own' % (vb, big))

print('C. the exponential function')
Ctot = quad(lambda u: .5*u**4*np.exp(-u)/np.expm1(-u)**2, 0, 60, epsabs=1e-12)[0]
K = 2*Ctot
check(abs(K/(4*np.pi**4/15)-1) < 1e-9, 'as the law: the function inside the action is 1 - mu -> k/Y^2 with k = 4 pi^4/15 = %.3f' % K)
check(abs((1-exp_law(200.)[0])*200**2/K-1) < 1e-3, 'the solved function at Y = 200 has (1 - mu) Y^2 = %.3f' % ((1-exp_law(200.)[0])*200**2))
k2 = (1-alpha2(300.)[0])*300**2
check(abs(k2-9/16) < 1e-4, 'alpha = 2 has k = %.4f = 9/16, so the ratio is %.1f' % (k2, K/k2))
dd = []
for y in np.geomspace(.02, 400, 160):
    m, mp_, _ = exp_inside(y)
    g_ = y*(m+y*mp_/2)
    dd.append((np.log10(y/(g_/-np.expm1(-np.sqrt(g_)))), g_/y))
dd = np.array(dd)
check(.012 < abs(dd[:, 0]).max() < .014 and dd[:, 1].max() < 1.002, 'inside the action: its law is within %.4f dex of the exponential one; g_obs falls below g_bar by %.2f per cent at most' % (abs(dd[:, 0]).max(), 100*(dd[:, 1].max()-1)))
bsize = [q/(2*(9.8/FOOT[0][1])**2) for q in (.25, k2)]
check(abs(bsize[0]/1.1e-23-1) < .05 and abs(bsize[1]/2.57e-23-1) < .01, 'coupling |B| = (1 - mu)/2 at 9.8 m/s^2, alpha = 2: printed 1.1e-23 (%.1e with chi = Y), %.1e with chi = (2/3) Y' % tuple(bsize))

print('D. the planets, local theory, perihelion drift for any memory time. Planets as test bodies about a fixed Sun: the Sun\'s own')
print('   motion (Sec. 10: its reflex to Jupiter is the tightest case for alpha = 2) is NOT in here, so a pass is a pass of perihelia only')
# a (AU), e, longitude of perihelion (deg), INPOP10a centre and half-width, mas per century (Fienga et al. 2011, Table 5)
PLANETS = (('Mercury', .38710, .2056, 77.46, .4, .6), ('Earth', 1., .0167, 102.94, -.2, .9),
           ('Mars', 1.52371, .0934, 336.06, -.04, .15), ('Saturn', 9.53668, .0539, 92.60, .15, .65))
room = lambda r, c, w: c+2*w if r > 0 else abs(c-2*w)            # two half-widths, on the side of the drift


def ecliptic(l, b):                                            # galactic to ecliptic axes, J2000
    l, b = np.radians((l, b))
    g = np.array([np.cos(b)*np.cos(l), np.cos(b)*np.sin(l), np.sin(b)])
    G = np.array([[-.0548755604, -.8734370902, -.4838350155], [.4941094279, -.4448296300, .7469822445], [-.8676661490, -.1980763734, .4559837762]])
    x, y, z = np.dot(G.T, g)
    e = np.radians(23.4392911)
    return np.array([x, y*np.cos(e)+z*np.sin(e), -y*np.sin(e)+z*np.cos(e)])


def mean_action(e, lamn, V, N=256):
    """<|v+V|^2 / y^2> with y = filtered |a|/g_a, units a = n = 1; the filter (M/(M + d/dt))^2 is exact on the Fourier series"""
    Mn = 2*np.pi*np.arange(N)/N
    E = Mn+e*np.sin(Mn)
    for _ in range(12):
        E = E-(E-e*np.sin(E)-Mn)/(1-e*np.cos(E))
    r = 1-e*np.cos(E)
    v = -np.sin(E)/r+V[0], np.sqrt(1-e*e)*np.cos(E)/r+V[1]
    y = 1/r**2
    if lamn > 0:
        y = np.fft.irfft(np.fft.rfft(y)/(1+.5j*lamn*np.arange(N//2+1))**2, N)
    return ((v[0]**2+v[1]**2+V[2]**2)/y**2).mean()


def turn(e, lamn, V, h=1e-3):                                  # (d perihelion/dt)/n for the tail 1 - mu = 1/Y^2, in (a0/g_a)^2
    return -np.sqrt(1-e*e)/e*(mean_action(e+h, lamn, V)-mean_action(e-h, lamn, V))/(2*h)/2


def planet(pl, lam, a0, k_, VV):
    nm, a, e, w, *_ = pl
    A = a*AU
    n, va, w = np.sqrt(GM/A**3), np.sqrt(GM/A), np.radians(w)
    V = (VV[0]*np.cos(w)+VV[1]*np.sin(w))/va, (-VV[0]*np.sin(w)+VV[1]*np.cos(w))/va, VV[2]/va
    return k_*turn(e, lam*YR*n, V)*(a0*A**2/GM)**2*n*100*YR*MAS


rest = np.zeros(3)
sat = PLANETS[3]
check(abs(turn(.01, 0, rest)+1) < 1e-3 and abs(turn(.01, 1e4, rest)-1) < 1e-3, 'Sun at rest: -1 (short memory) and +1 (long memory) times k (a0/g)^2 of a turn per turn')
mine, theirs = planet(sat, 0, FOOT[0][1], 9/16, 230e3*ecliptic(90, 0)), -16.7
check(abs(mine/theirs-1) < .01, 'short memory, alpha = 2, Sun at 230 km/s towards galactic rotation, Saturn: %.1f; rgv7_moving_sun.py, where the two theories agree, has %.1f' % (mine, theirs))
MOVE = 230e3*ecliptic(90, 0)
LAM = np.r_[0, np.geomspace(.01, 1e5, 141)]
FINE = np.linspace(3, 60, 1141)
for foot, a0 in FOOT:
    for nm, k_ in (('alpha = 2 inside', 9/16), ('exponential as the law', K)):
        worst = max(abs(planet(pl, l, a0, k_, rest))/room(planet(pl, l, a0, k_, rest), *pl[4:]) for pl in PLANETS for l in LAM)
        check(worst < 1, '%-9s %-23s Sun at rest: no planet uses more than %.2g of its room at any memory time from 0 to 1e5 yr' % (foot, nm, worst))
        s0, s1 = planet(sat, 0, a0, k_, MOVE), planet(sat, 1e5, a0, k_, MOVE)
        f_ = lambda l: all(abs(planet(pl, l, a0, k_, MOVE)) < room(planet(pl, l, a0, k_, MOVE), *pl[4:]) for pl in PLANETS[::-1])
        win = [l for l in FINE if f_(l)]
        if K == k_ and not win:                                  # a sliver could hide between grid points: look at Saturn's own zero
            l0 = brentq(lambda l: planet(sat, l, a0, k_, MOVE), 5, 30)
            win = [l for l in np.linspace(l0*.99, l0*1.01, 401) if f_(l)]
        print('    %-9s %-23s Sun at 230 km/s: Saturn %+.4g mas/cy at no memory, %+.4g at a long one (room about 1.2); all four perihelia pass for %s'
              % (foot, nm, s0, s1, 'lambda = %.2f to %.2f yr' % (win[0], win[-1]) if win else 'no lambda'))
        coarse = [l for l in LAM if f_(l) and not (3 < l < 60)]
        check(not coarse and s0 < -10 and s1 > 2, '%-9s %-23s outside 3 to 60 yr no memory time passes' % (foot, nm))
    least = 2/3*GM/(sat[1]*AU)**2/(1+sat[2])**2/a0
    check(np.exp(-np.sqrt(least)) < 1e-100, '%-9s exponential inside the action: 1 - mu < exp(-%.0f) for every planet at every memory time (orbits about a fixed Sun)' % (foot, np.sqrt(least)))

print('E. an outside field g_e on a galaxy that falls at the rate A, first order, at a moment when it is at rest in the frame')
s0, s1, s2 = sp.symbols('s0 s1 s2')                              # mu and its derivatives in Y
rh = sp.Matrix([sp.cos(t), sp.sin(t)])
ex, tau = sp.Matrix([1, 0]), sp.symbols('tau')
ve, ah = rh.diff(t), -rh
c_ = ah.dot(ex)
mom = s0*tau*ex+s1*Y0*c_*ve
mem = s1*Y0/2*(2*ve.dot(ex)*tau*ah+(ex-c_*ah))+s2*Y0**2/2*c_*ah
ddt = lambda F: F.diff(t)+F.diff(tau)
I_ = (ddt(mom)-ddt(ddt(mem))).subs(tau, 0).applyfunc(lambda z: sp.expand(sp.simplify(z)))    # inertia per unit A
check(sp.simplify(I_.subs({s0: 1, s1: 0, s2: 0})-ex) == sp.zeros(2, 1), 'control, mu = 1: falling at A = g_e leaves nothing')
mean = sp.simplify(sp.integrate(I_[0], (t, 0, 2*sp.pi))/(2*sp.pi))
swing = sp.simplify((I_[0].subs(t, 0)-I_[0].subs(t, sp.pi/2))/2)
print('    inertia along the field, orbit average: %s; swing around the orbit: %s' % (mean, sp.factor(swing)))
for nm, f in FUN:
    for y in (.1, 1.):
        sb = dict(zip((s0, s1, s2, Y0), (*f(y), y)))
        mn, sw = float(mean.subs(sb)), float(swing.subs(sb))
        left = 1-(mn+sw), 1-(mn+sw)/mn                            # force left at the two sides if A = g_e, and if A = g_e/mean
        check(abs(sw) > .02 and abs(mn-1) > .1, '%-30s Y = %.1f: left at both sides %.2f g_e if the galaxy falls at g_e, %.2f if it falls at the average rate; no common fall cancels it all round the orbit' % (nm, y, *left))
print('\nFAILED: %d' % len(bad) if bad else '\nALL CHECKS PASS')
sys.exit(1 if bad else 0)

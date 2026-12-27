#!/usr/bin/env python3
"""FCB1, parts C and D: one value of delta = lambda - 1 for the Sun, a lone star and galaxies. FROZEN_CRITERIA.md.

A body that carries the frame along has L_extra = -(1/2) H |v|^2 per unit mass, H(q) = q F(q X0), q = 1 - mu(chi), X0 = G M/(R c^2 delta)
(fcb1_frame.py). SRM1's force on the Sun is used with H in place of q. v is the velocity through the frame far away from the body.
Both a0 values, never pooled. Exits 1 if a check fails. Adopts nothing; kappa = 1/2 is FITTED."""
import os
import sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'SRM1_the_suns_own_motion'))
sys.path.insert(0, HERE)
import srm1 as s                                                 # noqa: E402
from fcb1_frame import Body, polytrope                            # noqa: E402

bad = []


def check(ok, what):
    print('  [%s] %s' % ('ok' if ok else 'FAIL', what))
    if not ok:
        bad.append(what)


GM, C2 = 1.32712440018e20, 299792458.**2
SUN = GM/(6.957e8*C2)                                            # G M/(R c^2)
G_STAR = (230e3)**2/(8.2e3*3.0857e16)                             # the pull on a star at the Sun's place in the Galaxy, m/s^2
A0 = {'canonical': 9.3619e-11, 'alt': 1.1279e-10}
LAMS = [0., .03, .2, 1., 3., 10.7, 30., 100., np.inf]
VGAL = s.FRAMES[1][1]
XQ = np.geomspace(1e-6, 1e11, 52)                                # (mean q) X0: how strongly the Sun carries
FUN = s.FUN


class Carry:
    """F of the body and H(q), H'(q), from a table of ln F against ln X"""
    def __init__(self, kind, cells=160):
        x = np.geomspace(1e-7, 1e13, 241)
        if kind == 'ball':
            p = np.sqrt(6*x)
            t = np.tanh(p)
            f = np.where(p < .05, 1-.8*x, 9*(p-t)/(p**3+6*(p-t)))
        else:
            f = Body(polytrope(3.), cells, 1.3).F(x)
        self.x, self.f = x, f
        self.sp = CubicSpline(np.log(x), np.log(f))
        self.d = self.sp.derivative()

    def H(self, q, X0):
        l = np.log(np.clip(q*X0, 1e-7, 1e13))
        F = np.exp(self.sp(l))
        return q*F, F*(1+self.d(l))


# ---- the full functions at Y = g/a0: (1 - mu, (1/2) Y dmu/dY)
def _law(x):
    u = brentq(lambda u: u*u/-np.expm1(-u)-x, 1e-12, 10+2*np.sqrt(x)+x)
    e, q = np.exp(-u), -np.expm1(-u)
    return e, e/((2*u*q-u*u*e)/q**2)


def star(fun, y):
    if fun == 'alpha = 2':
        x = 2*y/3
        w = np.sqrt(1+4*x**4)
        r = np.sqrt(2*x**4/(1+w))                                  # mu = r/x
        return 1-r/x, x*(2*x**2/(w*r)-r/x**2)/2
    if fun == 'exponential inside':
        q, d = _law(2*y/3)
        return q, y/3*d
    q = 2*quad(lambda x: x*_law(x)[0], 0, y, epsabs=1e-12, limit=200)[0]/y**2
    return q, q-_law(y)[0]


def tail(fun, a0):
    return s.inside if fun == 'exponential inside' else s.tail((s.K2 if fun == 'alpha = 2' else s.KLAW))


def force(A, W, V, H, d, a0, lam, dt, i0, i1, ww=None):
    """SRM1's extra acceleration of the Sun for one velocity V, with H for 1 - mu and d for dmu/dchi; ww: the long mean of W^2"""
    g = np.sqrt((A*A).sum(0))
    v = W+V[:, None]
    src = (v*v).sum(0)*d/2
    if np.isinf(lam):
        P = np.full_like(g, (ww+V.dot(V))*d[0]/2)
    else:
        P = s.smooth(src, lam, dt, True)
    j = slice(i0-4, i1+4)
    return s.der(H[j]*v[:, j], dt)+s.der2(2/(3*a0)*P[j]*A[:, j]/g[j], dt)


def run(job):
    """for one memory time: what the Earth-Mars distance shows, for every function, a0, body and carrying; and the mean q of the Sun"""
    lam, car = job
    kinds = tuple(car)
    dt = s.DAY
    N = int(round(((max(7*lam, 1.) if np.isfinite(lam) else 700.)+40)/dt))
    A, W = s.sun(dt*np.arange(-N, N+1))
    R = s.Range(0., 20., dt)
    i0, m = N, R.t.size
    pull = np.sqrt((A[:, i0:i0+m]**2).sum(0).mean())
    g = np.sqrt((A*A).sum(0))
    out, key, F = {}, [], []
    ww = (W*W).sum(0).mean()
    cut = slice(i0-4, i0+m+4 if np.isinf(lam) else None)           # what follows needs chi, which knows the past, only from here on
    Ac, Wc = A[:, cut], W[:, cut]
    for ft, a0 in s.FOOT:
        y = 2/3*g/a0
        c = np.full_like(y, y.mean()) if np.isinf(lam) else s.smooth(y, lam, dt)
        for fun in FUN:
            q, d = tail(fun, a0)(c[cut])
            qm = q[4:4+m].mean()
            out['q', fun, ft] = qm
            F.append(force(Ac, Wc, VGAL, q, d, a0, lam, dt, 4, 4+m, ww))
            key.append((fun, ft, 'none', 0))
            for k in kinds:
                for n, xq in enumerate(XQ):
                    H, H1 = car[k].H(q, xq/qm)
                    F.append(force(Ac, Wc, VGAL, H, H1*d, a0, lam, dt, 4, 4+m, ww))
                    key.append((fun, ft, k, n))
    F = -np.stack(F)
    rho = np.concatenate([R.trace(F[i:i+150], F[i:i+150]) for i in range(0, len(F), 150)])*s.AU
    gen, lean = [np.sqrt((R.left(rho, w)**2).mean(1)) for w in ('generous', 'lean')]
    da = np.sqrt((F*F).sum(1).mean(1))/pull
    for i, k in enumerate(key):
        out[k] = (da[i], gen[i], lean[i])
    if lam in (0., 10.7) or np.isinf(lam):                         # the program of SRM1 on the same case
        C = s.Case([lam] if np.isfinite(lam) else [100., lam])      # the same window for the mean of a very long memory
        out['srm1'] = {(fun, ft): tuple(C.rms(fun, ft, lam, VGAL, w) for w in ('da', 'generous', 'lean')) for fun in FUN for ft, _ in s.FOOT}
    return lam, out


def slow_part(lam):
    """Jupiter's circle, plus a steady pull g across the direction of travel: the window mean of the extra force along g, over (mean q) g"""
    dt = .02
    t = dt*np.arange(-60000, 60001)
    A, W = s.sun(t, {'Jupiter': s.EL['Jupiter'][:1]+(0.,)+s.EL['Jupiter'][2:]})
    V = 1.*s.KMS*np.array([0, 0, 1.])
    e = np.array([1., 0, 0])
    g = 1e-3*np.sqrt((A*A).sum(0)).mean()
    a0 = s.FOOT[0][1]
    i0, i1 = 10000, 110001
    f = []
    for sg in (1, -1):
        a, w = A+sg*g*e[:, None], W+sg*g*e[:, None]*t
        q, d = s.tail(s.K2)(s.smooth(2/3*np.sqrt((a*a).sum(0))/a0, lam, dt))
        f.append(force(a, w, V, q, d, a0, lam, dt, i0, i1))
    win = np.exp(-(t[i0:i1]/180)**2)
    return e.dot((f[0]-f[1])/2).dot(win)/win.sum()/(q[i0:i1].mean()*g)


def largest(o, fun, ft, kind, how):
    """the largest delta at which the Sun passes; how = 'not FAILS' or 'PASSES'"""
    v = np.array([o[fun, ft, kind, n] for n in range(len(XQ))])
    x = np.maximum(v[:, 0]/.01, v[:, 1]/15)
    if how == 'PASSES':
        x = np.maximum(x, v[:, 2]/1.5)
    ok = x < 1
    if ok[0]:
        return np.inf, x
    if not ok.any():
        return 0., x
    n = np.argmax(ok)
    l = np.interp(0, [np.log(x[n]), np.log(x[n-1])], [np.log(XQ[n]), np.log(XQ[n-1])])
    return SUN*o['q', fun, ft]/np.exp(l), x


def smallest(car, fun, ft, part):
    """the smallest delta at which the lone star keeps this part of the law's extra pull"""
    q, h = star(fun, G_STAR/A0[ft])
    D = np.geomspace(1e-12, 1, 2401)
    H, H1 = car.H(q, SUN/D)
    k = (H-h*H1)/(q-h)
    return D[np.argmax(k >= part)], np.interp(np.log(1e-7), np.log(D), k), q-h


if __name__ == '__main__':
    kinds = ('polytrope', 'ball')
    car = {k: Carry(k) for k in kinds}
    print('CHECKS')
    fine = Carry('polytrope', 320)
    X = np.geomspace(1e-5, 1e11, 200)
    dH = [np.abs(a/b-1).max() for a, b in zip(car['polytrope'].H(1., X), fine.H(1., X))]
    check(max(dH) < 1e-3, 'star-like body: H and its slope change by %.0e and %.0e when the grid is halved' % tuple(dH))
    H = car['polytrope'].H(X, 1.)[0]
    check((np.diff(H) > 0).all() and (H <= X).all(), 'carrying only weakens the law: H <= q, and H rises with q up to the constant %.2f/X0' % (car['polytrope'].f*car['polytrope'].x)[-1])
    for fun, K in (('alpha = 2', s.K2), ('exponential as the law', s.KLAW)):
        q = star(fun, 400.)[0]
        check(abs(q*(2/3*400)**2/K-1) < 1e-3, '%s: the full function has the tail that is used for the Sun (%.4f)' % (fun, q*(2/3*400)**2/K))
    check(all(abs(star(f, 1e-3)[0]+0-1) < 2e-2 and abs((1-star(f, 1e-3)[0]+star(f, 1e-3)[1])/1e-3-1) < 2e-2 for f in FUN), 'deep limit of the three functions: mu + chi mu\'/2 = g/a0')
    with ProcessPoolExecutor(4) as ex:
        R = dict(ex.map(run, [(l, car) for l in LAMS[::-1]]))
    w = max(abs(a/b-1) for l in R if 'srm1' in R[l] for k, t in R[l]['srm1'].items() for a, b in zip(R[l][k+('none', 0)], t))
    check(w < 1e-3, 'carrying switched off: SRM1\'s own program gives the same three numbers in 18 cases, to %.0e' % w)
    w = max(abs(R[l][f, ft, k, 0][1]/R[l][f, ft, 'none', 0][1]-1) for l in R for f in FUN for ft in A0 for k in kinds)
    check(w < .02, 'weakest carrying on the grid: within %.1e of no carrying' % w)

    r = {l: slow_part(l) for l in (0., 3.)}
    check(all(abs(x-1) < 1e-2 for x in r.values()), 'part D: a steady outside pull g on a Sun that circles far harder: the lasting extra pull is (mean of 1 - mu) g, to %s' % ', '.join('%.0e' % abs(x-1) for x in r.values()))

    print('\nC. delta = lambda - 1.  S: the largest at which the Sun passes; T: the smallest at which a lone star keeps the law')
    for ft in A0:
        for fun in FUN:
            print('\n%s a0, %s' % (ft.upper(), fun))
            words = {}
            for k in kinds:
                for part in (.5, .1, .9):
                    T, at7, full = smallest(car[k], fun, ft, part)
                    if part == .5:
                        print('  %-9s the law adds %.3f of the star\'s pull; T = %.2g for half of it; at delta = 1e-7, the largest the paper allows, it keeps %.3f' % (k, full, T, at7))
                    for how in ('not FAILS', 'PASSES'):
                        S = [largest(R[l], fun, ft, k, how)[0] for l in LAMS]
                        r = max(S)/T
                        words[k, part, how] = 'NO SETTING WORKS' if r < .1 else 'A SETTING WORKS' if r >= 1 else 'CANNOT TELL'
                        if part == .5:
                            print('    S (%s) by memory time: %s' % (how, ', '.join('%g yr %.1e' % (l, x) for l, x in zip(LAMS, S))))
                            print('    -> T/S at best %.1e: %s' % (T/max(S) if max(S) else np.inf, words[k, part, how]))
            main = words['polytrope', .5, 'not FAILS']
            ch = [k for k, w in words.items() if w != main]
            print('  WORD: %s%s' % (main, ', FRAGILE: %s' % ch if ch else '; none of the %d variations changes it' % (len(words)-1)))

    print('\nD. the Sun with its planets on its way round the Galaxy: the part of the law\'s extra pull that it keeps, at most (no carrying)')
    for ft in A0:
        for fun in FUN:
            q, h = star(fun, G_STAR/A0[ft])
            r = [R[l]['q', fun, ft]/(q-h) for l in LAMS]
            print('  %-9s %-24s %.1e to %.1e over the memory times -> %s' % (ft, fun, min(r), max(r), 'THE SUN LOSES THE LAW' if max(r) < .1 else 'KEEPS IT' if min(r) > .5 else 'CANNOT TELL'))

    print('\nThe Sun at the setting T that suits a lone star (star-like body, largest 1 - mu of the Sun in 20 years, no memory)')
    A, _ = s.sun(s.DAY*np.arange(7305))
    gs = np.sqrt((A*A).sum(0))
    for ft, a0 in s.FOOT:
        for fun in FUN:
            T = smallest(car['polytrope'], fun, ft, .5)[0]
            q = tail(fun, a0)(2/3*gs/a0)[0].max()
            print('  %-9s %-24s T = %.1e: the Sun carries the frame along by at most %.0e of its speed' % (ft, fun, T, 1-np.exp(car['polytrope'].sp(np.log(max(q*SUN/T, 1e-7)))) if q*SUN/T > 1e-7 else 2*q*SUN/T))

    print('\nG. galaxies (no vote): G M/(R c^2) decides who carries the frame first. How fast the frame passes a uniform ball, over its speed, with 1 - mu = 0.5')
    kpc, Ms = 3.0857e19, 1.989e30
    B = lambda x: np.exp(car['ball'].sp(np.log(x)))
    gal = 6.674e-11*6e10*Ms/(5*kpc*C2)
    for nm, x in (('the Sun', SUN), ('red dwarf, 0.2 Msun, 0.22 Rsun', SUN*.2/.22), ('red giant, 1 Msun, 100 Rsun', SUN/100), ('spiral, 6e10 Msun in 5 kpc', gal),
                  ('dwarf, 1e8 Msun in 1 kpc', 6.674e-11*1e8*Ms/(kpc*C2)), ('gas cloud, 1e5 Msun in 20 pc', 6.674e-11*1e5*Ms/(.02*kpc*C2))):
        print('  %-34s %.1e; delta = 1e-6: %.2f; delta = 1e-7: %.2f' % (nm, x, B(.5*x/1e-6), B(.5*x/1e-7)))
    rho = .1*Ms/(1e-3*kpc)**3
    print('  scale on which smooth matter of 0.1 Msun/pc^3 carries the frame, 1 - mu = 0.5, delta = 1e-7: %.2f kpc' % (np.sqrt(C2*1e-7/(8*np.pi*6.674e-11*rho*.5))/kpc))
    print('  a spiral made of Suns: each star holds the frame around it only with H <= 3/(2 X0), so together they never carry it far (1 - mu = 0.5):')
    for d in (1e-5, 1e-6, 1e-7, 1e-8, 1e-10, 1e-12):
        H = car['polytrope'].H(.5, SUN/d)[0]
        print('    delta = %.0e: a star keeps H = %.2g of its 0.5; the frame passes the spiral at %.2f of its speed' % (d, H, B(H*gal/d)))
    print('\nFAILED: %d, no word given' % len(bad) if bad else '\nALL CHECKS PASS')
    sys.exit(1 if bad else 0)

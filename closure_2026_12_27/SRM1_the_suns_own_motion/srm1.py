#!/usr/bin/env python3
"""SRM1: the Sun's own motion in the local action of the covariant modified-inertia paper (version 9). FROZEN_CRITERIA.md.

Equation of motion of a body, from L = (1/2) v^2 mu(chi) - Phi, chi = F[(2/3)|a|/a0], F = (1 + (lambda/2) d/dt)^-2:
    d/dt(mu v) - d2/dt2[ (2/(3 a0)) (a/|a|) F+( (1/2) v^2 mu'(chi) ) ] = pull,        F+ = the same filter backwards in time
so the acceleration Newton lacks is  da = d/dt[(1 - mu) v] + d2/dt2[ ... ], taken here on Newton's path of the Sun.
v = V + w: V the Sun's speed through the preferred frame, w its loop about the common centre of mass. da is a polynomial
in V with five terms (1, Vx, Vy, Vz, V^2), so one run serves every speed and direction.
Units AU, year. Both a0 footings, never pooled. Exits 1 if a check fails. Adopts nothing; kappa = 1/2 is FITTED."""
import sys
import numpy as np
from scipy.signal import lfilter

AU, YR = 1.495978707e11, 3.15576e7
FOOT = (('canonical', 9.3619e-11*YR**2/AU), ('alt', 1.1279e-10*YR**2/AU))
KMS = 1e3*YR/AU
DAY = 1/365.25
bad = []


def check(ok, what):
    print('  [%s] %s' % ('ok' if ok else 'FAIL', what))
    if not ok:
        bad.append(what)


# J2000 mean elements (Standish): a, e, i, mean longitude, longitude of perihelion, node (deg), rate of longitude (deg/century); GM in km^3/s^2
EL = {'Mercury': (.38709927, .20563593, 7.00497902, 252.25032350, 77.45779628, 48.33076593, 149472.67411175, 22031.87),
      'Venus': (.72333566, .00677672, 3.39467605, 181.97909950, 131.60246718, 76.67984255, 58517.81538729, 324858.59),
      'Earth': (1.00000261, .01671123, -.00001531, 100.46457166, 102.93768193, 0., 35999.37244981, 403503.24),
      'Mars': (1.52371034, .09339410, 1.84969142, -4.55343205, -23.94362959, 49.55953891, 19140.30268499, 42828.37),
      'Jupiter': (5.20288700, .04838624, 1.30439695, 34.39644051, 14.72847983, 100.47390909, 3034.74612775, 126712764.8),
      'Saturn': (9.53667594, .05386179, 2.48599187, 49.95424423, 92.59887831, 113.66242448, 1222.49362201, 37940585.2),
      'Uranus': (19.18916464, .04725744, .77263783, 313.23810451, 170.95427630, 74.01692503, 428.48202785, 5794548.6),
      'Neptune': (30.06992276, .00859048, 1.77004347, -55.12002969, 44.96476227, 131.78422574, 218.45945325, 6836527.1)}
# rough orbits, only as extra freedom for the generous fit
ASTEROIDS = {'Ceres': (2.767, .078, 10.6, 160., 153., 80.4, None, 62.6), 'Pallas': (2.772, .231, 34.8, 200., 123., 173.1, None, 13.7),
             'Vesta': (2.362, .089, 7.1, 250., 255., 103.9, None, 17.3)}
UNIT = 1e9*YR**2/AU**3
GMS = 1.32712440018e11*UNIT


def kepler(el, t, shift=0.):
    a, e, i, L, w, O, rate, gm = el
    n = np.radians(rate)/100 if rate else np.sqrt(GMS/a**3)
    M = np.radians(L+shift-w)+n*t
    M = (M+np.pi) % (2*np.pi)-np.pi
    E = M+e*np.sin(M)
    for _ in range(6 if e > .05 else 4):
        s, c = np.sin(E), np.cos(E)
        E -= (E-e*s-M)/(1-e*c)
    s, c = np.sin(E), np.cos(E)
    b = np.sqrt(1-e*e)
    i, O, o = np.radians((i, O, w-O))
    P = np.array([np.cos(o)*np.cos(O)-np.sin(o)*np.sin(O)*np.cos(i), np.cos(o)*np.sin(O)+np.sin(o)*np.cos(O)*np.cos(i), np.sin(o)*np.sin(i)])
    Q = np.array([-np.sin(o)*np.cos(O)-np.cos(o)*np.sin(O)*np.cos(i), -np.sin(o)*np.sin(O)+np.cos(o)*np.cos(O)*np.cos(i), np.cos(o)*np.sin(i)])
    r = a*(np.outer(P, c-e)+np.outer(Q, b*s))
    v = a*n/(1-e*c)*(np.outer(P, -s)+np.outer(Q, b*c))
    return r, v, n*n*a**3


def sun(t, planets=EL, shift=None):
    """acceleration of the Sun, and its velocity about the common centre of mass; the first is the exact derivative of the second"""
    A, W = np.zeros((3, t.size)), np.zeros((3, t.size))
    tot = GMS+sum(p[7]*UNIT for p in planets.values())
    for k, p in planets.items():
        r, v, g = kepler(p, t, (shift or {}).get(k, 0.))
        f = p[7]*UNIT/tot
        A += f*g*r/np.sqrt((r*r).sum(0))**3
        W -= f*v
    return A, W


def galactic(l, b):                                            # galactic to ecliptic axes, J2000
    l, b = np.radians((l, b))
    g = np.array([np.cos(b)*np.cos(l), np.cos(b)*np.sin(l), np.sin(b)])
    G = np.array([[-.0548755604, -.8734370902, -.4838350155], [.4941094279, -.4448296300, .7469822445], [-.8676661490, -.1980763734, .4559837762]])
    x, y, z = np.dot(G.T, g)
    e = np.radians(23.4392911)
    return np.array([x, y*np.cos(e)+z*np.sin(e), -y*np.sin(e)+z*np.cos(e)])


FRAMES = (('Sun at rest', np.zeros(3)), ('230 km/s (Galaxy)', 230*KMS*galactic(90, 0)), ('370 km/s (CMB)', 369.8*KMS*galactic(264.02, 48.25)))


def smooth(x, lam, dt, back=False):
    """(1 + (lam/2) d/dt)^-2 x; exact for a function that is straight between grid points"""
    if lam == 0:
        return x
    h = 2*dt/lam
    e, p = np.exp(-h), -np.expm1(-h)/h
    m = x.mean()
    y = (x[::-1] if back else x)-m
    for _ in range(2):
        y = lfilter([1-p, p-e], [1, -e], y)
    return (y[::-1] if back else y)+m


# ---- the three functions, as (1 - mu, dmu/dchi)
def tail(K):
    return lambda c: (K/c**2, 2*K/c**3)


def inside(c):                                                 # mu = 1 - e^-u, chi = u^2/mu
    u = np.sqrt(c)
    for _ in range(30):
        u = np.sqrt(c*-np.expm1(-u))
    e, q = np.exp(-u), -np.expm1(-u)
    return e, e/(2*u/q-u*u*e/q**2)


K2, KLAW = 1/4, 4/9*4*np.pi**4/15                              # alpha = 2: 1 - 1/(4 chi^2); the law: 1 - (4 pi^4/15)(a0/|a|)^2, chi = (2/3)|a|/a0
C1 = np.array([4/5, -1/5, 4/105, -1/280])
C2 = np.array([8/5, -1/5, 8/315, -1/560])


def der(f, dt):                                                # eighth order, loses four points at each end
    n = f.shape[-1]
    return sum(c*(f[..., 4+k:n-4+k]-f[..., 4-k:n-4-k]) for k, c in enumerate(C1, 1))/dt


def der2(f, dt):
    n = f.shape[-1]
    return (sum(c*(f[..., 4+k:n-4+k]+f[..., 4-k:n-4-k]) for k, c in enumerate(C2, 1))-205/72*f[..., 4:n-4])/dt**2


def extra(A, W, fun, a0, lam, dt, i0, i1):
    """the five terms of da on grid points i0..i1-1; lam = inf: the memory holds the long mean"""
    g = np.sqrt((A*A).sum(0))
    y = 2/3*g/a0
    far = np.isinf(lam)
    c = np.full_like(y, y.mean()) if far else smooth(y, lam, dt)
    s, d = fun(c)
    ww = (W*W).sum(0)
    src = [ww*d/2, W[0]*d, W[1]*d, W[2]*d, d/2]
    P = [np.full_like(y, x.mean()) for x in src] if far else [smooth(x, lam, dt, True) for x in src]
    if far:
        P[1:4] = [np.zeros_like(y)]*3                          # the mean of w is zero in the long run
    j = slice(i0-4, i1+4)
    n = A[:, j]/g[j]
    Q = 2/(3*a0)*np.stack([p[j]*n for p in P])
    m = np.zeros_like(Q)
    m[0] = s[j]*W[:, j]
    for k in range(3):
        m[1+k, k] = s[j]
    return der(m, dt)+der2(Q, dt)


# ---- the Earth-Mars distance: linear response, and the fit
class Range:
    def __init__(self, t0, span, dt, shift=None):
        n = 2*int(round(span/(4*dt)))
        self.t = t = t0+dt*np.arange(2*n+1)
        self.dt, self.n = dt, n
        sh = shift or {}
        self.pos = {k: kepler(p, t, sh.get(k, 0.))[0] for k, p in {**EL, **ASTEROIDS}.items()}
        self.T = {}
        for b in ('Earth', 'Mars'):
            r = self.pos[b]
            d = np.sqrt((r*r).sum(0))
            self.T[b] = GMS*(3*np.einsum('it,jt->tij', r, r)/d[:, None, None]**5-np.eye(3)/d[:, None, None]**3)
        u = self.pos['Mars']-self.pos['Earth']
        self.u = (u/np.sqrt((u*u).sum(0)))[:, ::4]
        start = []
        for b, s in (('Earth', -1), ('Mars', 1)):
            start.append(s*self.along(self.solve(b, np.zeros((6, 3, t.size)), np.eye(6))))
        f = {b: [] for b in ('Earth', 'Mars')}
        for b in f:
            r = self.pos[b]
            d = np.sqrt((r*r).sum(0))
            f[b].append(-GMS*r/d**3)                             # the Sun's mass
            for k, p in {**EL, **ASTEROIDS}.items():
                q = self.pos[k]
                x = q-r
                dx = np.sqrt((x*x).sum(0))
                f[b].append(p[7]*UNIT*((0 if k == b else x/np.where(dx > 0, dx, 1)**3)-q/np.sqrt((q*q).sum(0))**3))
            f[b].append(-r/d**5)                                 # flattening
            f[b].append(r)                                       # ring of asteroids outside both orbits
        both = self.trace(np.stack(f['Earth']), np.stack(f['Mars']))
        self.full = np.vstack(start+[both, np.ones((1, both.shape[1]))])
        self.base = {'lean': self.basis(self.full[:13]), 'generous': self.basis(self.full)}

    @staticmethod
    def basis(c):
        c = c/np.sqrt((c*c).sum(1))[:, None]
        U, s, _ = np.linalg.svd(c.T, full_matrices=False)
        return U[:, s > 1e-9*s[0]]

    def solve(self, b, f, y0=None):                            # RK4, step 2 dt, many forces at once; returns the displacement
        T, H = self.T[b], 2*self.dt
        x = np.zeros(f.shape[:2]) if y0 is None else y0[:, :3].copy()
        v = np.zeros(f.shape[:2]) if y0 is None else y0[:, 3:].copy()
        out = np.empty((self.n+1,)+f.shape[:2])
        out[0] = x
        F = np.ascontiguousarray(np.moveaxis(f, 2, 0))
        for i in range(self.n):
            j = 2*i
            k1 = x.dot(T[j])+F[j]
            k2 = (x+H/2*v).dot(T[j+1])+F[j+1]
            k3 = (x+H/2*v+H*H/4*k1).dot(T[j+1])+F[j+1]
            k4 = (x+H*v+H*H/2*k2).dot(T[j+2])+F[j+2]
            x = x+H*v+H*H/6*(k1+k2+k3)
            v = v+H/6*(k1+2*k2+2*k3+k4)
            out[i+1] = x
        return np.moveaxis(out, 0, 2)

    def along(self, x):                                         # displacement on every second grid point -> distance on every fourth
        return (x[..., ::2]*self.u).sum(1)

    def trace(self, fe, fm):
        return self.along(self.solve('Mars', fm)-self.solve('Earth', fe))

    def left(self, rho, fit):
        U = self.base[fit]
        return rho-rho.dot(U).dot(U.T)


LAMS = np.sort(np.r_[0, np.geomspace(.01, 300, 31), 10.7, np.inf])


class Case:
    """Everything for one grid: Gram matrices of the five terms, for da itself and for what a fit leaves of its trace."""
    def __init__(self, lams, dt=DAY, t0=0., span=20., shift=None):
        top = max([l for l in lams if np.isfinite(l)])
        N = int(round((max(7*top, 100.)+40)/dt))
        A, W = sun(dt*np.arange(-N, N+1), shift=shift)
        self.R = R = Range(t0, span, dt, shift)
        i0, m = N+int(round(t0/dt)), R.t.size
        self.pull = np.sqrt((A[:, i0:i0+m]**2).sum(0).mean())
        self.lams = lams
        jobs = [('tail', None, tail(1.), 1.)]+[('inside', nm, inside, a0) for nm, a0 in FOOT]
        F, key = [], []
        for l in lams:
            h = N if np.isinf(l) else min(N, int(round((max(7*l, 1.)+40)/dt)))
            sl = slice(N-h, N+h+1)
            for nm, ft, fun, a0 in jobs:
                F.append(extra(A[:, sl], W[:, sl], fun, a0, l, dt, i0-(N-h), i0-(N-h)+m))
                key.append((nm, ft, l))
        F = np.stack(F)                                          # job, 5, 3, t
        f = -F.reshape(-1, 3, m)                                 # seen from the Sun, every planet is pushed the other way
        rho = R.trace(f, f).reshape(len(F), 5, -1)*AU
        self.g = {}
        for k, f, r in zip(key, F, rho):
            self.g[k] = {'da': np.einsum('ait,bit->ab', f, f)/m}
            for q in ('lean', 'generous'):
                z = R.left(r, q)
                self.g[k][q] = z.dot(z.T)/z.shape[1]

    def gram(self, fun, foot, lam, what):
        if fun == 'exponential inside':
            return self.g['inside', foot, lam][what]
        k = (K2 if fun == 'alpha = 2' else KLAW)*dict(FOOT)[foot]**2
        return self.g['tail', None, lam][what]*k*k

    def rms(self, fun, foot, lam, V, what):
        c = np.r_[1, V, np.dot(V, V)]
        z = np.sqrt(max(c.dot(self.gram(fun, foot, lam, what)).dot(c), 0))
        return z/self.pull if what == 'da' else z

    def word(self, *a):
        if self.rms(*a, 'da') > .01 or self.rms(*a, 'generous') > 15:
            return 'FAILS'
        return 'PASSES' if self.rms(*a, 'lean') < 1.5 else 'CANNOT TELL'


FUN = ('alpha = 2', 'exponential as the law', 'exponential inside')
_i = np.arange(400)+.5
_z = 1-2*_i/400
SPH = np.stack([np.sqrt(1-_z**2)*np.cos(np.pi*(1+5**.5)*_i), np.sqrt(1-_z**2)*np.sin(np.pi*(1+5**.5)*_i), _z], 1)
SPEED = np.geomspace(.01, 3000, 260)*KMS
_c = np.concatenate([np.ones((len(SPEED), len(SPH), 1)), SPEED[:, None, None]*SPH[None], np.repeat((SPEED**2)[:, None, None], len(SPH), 1)], 2)


def top_speed(G, limit):
    """largest speed at which the rms is still below the limit in some direction (0 if it is above it at every speed)"""
    low = ((_c.dot(G)*_c).sum(2).min(1) < limit**2)
    return SPEED[low].max()/KMS if low.any() else 0.


def tests():
    print('CHECKS')
    dt = DAY
    t = dt*np.arange(-int(140/dt), int(140/dt)+1)
    A, W = sun(t)
    g = np.sqrt((A*A).sum(0))
    check(np.abs(der(W, dt)-A[:, 4:-4]).max()/np.abs(A).max() < 1e-7, 'the pull on the Sun is the derivative of its velocity; pull %.0f to %.0f a0 (canonical), speed %.1f m/s rms'
          % (g.min()/FOOT[0][1], g.max()/FOOT[0][1], np.sqrt((W*W).sum(0).mean())/KMS*1e3))
    a0 = FOOT[0][1]
    n = t.size
    z = extra(A, W, lambda c: (0*c, 0*c), a0, 3., dt, n//2, n//2+1000)
    check(np.abs(z).max() == 0, 'mu = 1: no extra acceleration')
    Ac, Wc = sun(t, {'Jupiter': EL['Jupiter'][:1]+(0.,)+EL['Jupiter'][2:]})
    g = np.sqrt((Ac*Ac).sum(0)).mean()
    part = K2/(2/3*g/a0)**2*g
    for l in (0., 3., np.inf):
        z = extra(Ac, Wc, tail(K2), a0, l, dt, n//2, n//2+4000)
        check(np.abs(z[0]).max()/part < 2e-5, 'exact circle, Sun at rest, tail 1/g^2, memory %s yr: the two parts cancel to %.0e' % (l, np.abs(z[0]).max()/part))
        V, w = 230*KMS, np.sqrt((Wc*Wc).sum(0)).mean()
        want = K2/(2/3*g/a0)**2*V*V/w**2*g                         # (V/w)^2 (1/2) chi mu' g
        got = np.sqrt((z[4]**2).sum(0).mean())*V*V
        check(abs(got/want-1) < 1e-3, '  at 230 km/s the V^2 term is %.1f times Jupiter\'s pull, by hand %.1f' % (got/g, want/g))
    rng = np.random.default_rng(7)
    wd = 1.3
    b0 = np.exp(-(t/wd)**2)                                       # the gradient of the action itself, along a smooth shift of the path
    b1, b2 = -2*t/wd**2*b0, (4*t**2/wd**4-2/wd**2)*b0
    for nm, fun in (('alpha = 2', tail(K2)), ('exponential inside', inside)):
        for l, V in ((0., FRAMES[1][1]), (.5, FRAMES[0][1]), (10.7, FRAMES[1][1])):
            e = rng.normal(size=3)

            def S(x):
                a = A+x*e[:, None]*b2
                v = W+V[:, None]+x*e[:, None]*b1
                c = smooth(2/3*np.sqrt((a*a).sum(0))/a0, l, dt)
                return -((v*v).sum(0)/2*fun(c)[0])*dt
            h = 1e-6
            num = (S(h)-S(-h))[t > -80].sum()/(2*h)               # the first 60 years hold only the start of the filter, which knows the mean of the whole window
            i0, i1 = n//2-int(8/dt), n//2+int(8/dt)
            f = np.einsum('k,kit->it', np.r_[1, V, V.dot(V)], extra(A, W, fun, a0, l, dt, i0, i1))
            ana = (e.dot(f)*b0[i0:i1]).sum()*dt
            check(abs(num/ana-1) < 1e-4, 'gradient of the action, %s, memory %.1f yr, Sun at %.0f km/s: %.5g against %.5g' % (nm, l, np.sqrt(V.dot(V))/KMS, num, ana))
    R = Range(0., 35., dt)
    mix = rng.normal(size=len(R.full)).dot(R.full/np.sqrt((R.full**2).mean(1))[:, None])
    check(np.sqrt((R.left(mix, 'generous')**2).mean()) < 1e-6*np.sqrt((mix**2).mean()), 'a pure change of starting values, masses and offset is fitted away (%d free numbers, %d independent)' % (len(R.full), R.base['generous'].shape[1]))
    A, W = sun(R.t)
    g = np.sqrt((A*A).sum(0))
    f = -(a0**2/2/g*A/g)[None]
    m = [np.sqrt((R.left(R.trace(f, f)*AU, q)**2).mean()) for q in ('lean', 'generous')]
    check(4.4 < m[0] < 17.8, 'the record\'s older test, an extra pull a0^2/2g on the Sun over 35 years: %.1f m left (lean), %.1f m (generous); the record has 8.9 m' % tuple(m))


def show(C):
    for nm, _ in FOOT:
        print('\n%s a0' % nm.upper())
        for fun in FUN:
            print('  %s' % fun)
            print('    memory (yr) | ' + ' | '.join('%-42s' % f for f, _ in FRAMES) + ' | top speed that passes; above this every direction fails (km/s)')
            ws = {f: [] for f, _ in FRAMES}
            for l in C.lams:
                row = []
                for f, V in FRAMES:
                    w = C.word(fun, nm, l, V)
                    ws[f].append(w)
                    da = C.rms(fun, nm, l, V, 'da')
                    row.append('%-42s' % ('%s  da/pull %.2g' % (w, da) if da > .01 else '%s  %.3g m (lean fit %.3g m)' % (w, C.rms(fun, nm, l, V, 'generous'), C.rms(fun, nm, l, V, 'lean'))))
                print('    %11.4g | %s | %.3g; %.3g' % (l, ' | '.join(row), top_speed(C.gram(fun, nm, l, 'lean'), 1.5), top_speed(C.gram(fun, nm, l, 'generous'), 15.)))
            for f, _ in FRAMES:
                s = set(ws[f])
                ok = [l for l, w in zip(C.lams, ws[f]) if w == 'PASSES']
                say = 'NO MEMORY TIME PASSES' if s == {'FAILS'} else 'PASSES AT EVERY MEMORY TIME TRIED' if s == {'PASSES'} else 'passes for %s; %s' % ('%.3g to %.3g yr' % (ok[0], ok[-1]) if ok else 'none', {w: ws[f].count(w) for w in sorted(s)})
                print('    -> %-18s %s' % (f, say))


def fragile(C):
    few = [0., LAMS[np.argmin(np.abs(LAMS-.33))], 10.7, LAMS[np.argmin(np.abs(LAMS-100))], np.inf]
    print('\nFRAGILE? words at memory %s yr, for every function, frame and a0' % ', '.join('%.3g' % l for l in few))
    VV = dict(FRAMES)
    keys = [(fun, nm, l, f) for fun in FUN for nm, _ in FOOT for l in few for f, _ in FRAMES]
    for what, kw in (('step halved', dict(dt=DAY/2)), ('10 years', dict(t0=10., span=10.)), ('35 years', dict(t0=-15., span=35.)),
                     ('Jupiter +0.3, Saturn -0.8 deg', dict(shift={'Jupiter': .3, 'Saturn': -.8})), ('Jupiter -0.3, Saturn +0.8 deg', dict(shift={'Jupiter': -.3, 'Saturn': .8}))):
        c = Case(few, **kw)
        ch = [(k, C.word(*k[:3], VV[k[3]]), c.word(*k[:3], VV[k[3]])) for k in keys]
        ch = [x for x in ch if x[1] != x[2]]
        rat = [c.rms(*k[:3], VV[k[3]], 'generous')/C.rms(*k[:3], VV[k[3]], 'generous') for k in keys]
        print('  %-30s %d of %d words change; what is left changes by a factor %.2f to %.2f' % (what, len(ch), len(keys), min(rat), max(rat)))
        for x in ch:
            print('      ', *x)


if __name__ == '__main__':
    tests()
    if bad:
        print('\nCHECKS FAILED: %d, no word given' % len(bad))
        sys.exit(1)
    main = Case(LAMS)
    show(main)
    fragile(main)
    print('\nALL CHECKS PASS')

"""HEQ4: set-up of the runs round heq4.c. Units kpc, km/s, Msun, time kpc/(km/s) = TU Gyr. The histories and the ball are HSF1's section 4, worked as in HSF1B's plan.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import ctypes as C
import math
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EXT = os.path.join(HERE, "..", "..", "_external_data", "heq4")
os.makedirs(EXT, exist_ok=True)
KPC = 3.0856776e19
G = 6.6743e-11 * 1.98892e30 / KPC / 1e6
A0 = {f: a * KPC / 1e6 for f, a in dict(canonical=9.3603e-11, alt=1.1312e-10).items()}
TU = KPC / 1e3 / 3.15576e16
h = .674
H0, OB, RAT = h * .1, .0224 / h ** 2, 5.41
OM = (1 + RAT) * OB
OL = 1 - OM
RHO0 = 3 * H0 ** 2 * OM / (8 * math.pi * G)
Hz = lambda z: H0 * math.sqrt(OM * (1 + z) ** 3 + OL)
t_of_z = lambda z: 2 / (3 * H0 * math.sqrt(OL)) * math.asinh(math.sqrt(OL / OM) * (1 + z) ** -1.5)
z_of_t = lambda t: (math.sinh(1.5 * H0 * math.sqrt(OL) * t) * math.sqrt(OM / OL)) ** (-2 / 3) - 1
T0 = t_of_z(0)
MS, RH = (1e9, 1e10, 1e11), {1e9: 2., 1e10: 4., 1e11: 8.}
ah = lambda M: RH.get(M, 2.) / (1 + math.sqrt(2))
law = lambda n: n / 2 + np.sqrt(n * n / 4 + n)
gb = lambda M, r: G * M / (r + ah(M)) ** 2
HIST = [(tc, dt, d, X) for tc in (1.5, 6.) for dt in (.3, 2.5) for d, X in (("flat", 1.), ("dense", 1.), ("dense", 3.))]
Y0 = .13
LIM = {"FIXED": lambda t: 1., "RISING": lambda t: (1 + z_of_t(t)) ** .8, "HUBBLE": lambda t: Hz(z_of_t(t)) / H0}


class Par(C.Structure):
    _fields_ = [(k, C.c_double) for k in "G a0 Mb ah lam ratio X rmin cdt dtmax tab0 dtab push eps Om H0 rhoc0 rhob0 xR".split()] + [(k, C.c_int) for k in "n nreg ntab expand spread pad".split()]


def build():
    so, src = os.path.join(EXT, "core.so"), os.path.join(HERE, "heq4.c")
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src):
        tmp = f"{so}.{os.getpid()}"
        assert os.system(f"cc -O3 -shared -fPIC -o '{tmp}' '{src}'") == 0
        os.replace(tmp, so)
    return C.CDLL(so)


L_ = build()
V = np.ctypeslib.ndpointer(float, flags="C")
VI = np.ctypeslib.ndpointer(np.int32, flags="C")
F, PP = C.c_double, C.POINTER(Par)
L_.stick.argtypes, L_.stick.restype = [PP, F, F] + [V] * 10, C.c_long
L_.pass_ = getattr(L_, "pass")
L_.pass_.argtypes, L_.pass_.restype = [PP, F, F] + [V] * 3 + [VI] + [V] * 4 + [F], C.c_long
L_.field_energy.argtypes, L_.field_energy.restype = [PP, V, V, F, C.c_int], F


class Run:
    def __init__(s, foot, M, R, m, lim, w, y0=Y0, eps=.003, nreg=0, X=1., ratio=1e30, lam=0., cdt=.2, push=1., expand=0, dtmax=2., v=None, tab=(0., 1.05 * T0), streams=False, D0=None, spread=0, j=0.):
        n, nt = len(R), 6000
        s.D0 = y0 / (1 + y0) if D0 is None else D0
        s.t0, tt = tab[0], np.linspace(tab[0], tab[1], nt)
        s.TD, s.Tw, s.tt = np.array([s.D0 * lim(q) for q in tt]), np.array([w(q) for q in tt], float), tt
        s.p = Par(G=G, a0=A0[foot], Mb=M, ah=ah(M), lam=lam, ratio=ratio, X=X, rmin=.02, cdt=cdt, dtmax=dtmax / TU / 1e3, tab0=tt[0], dtab=tt[1] - tt[0], push=push, eps=eps, Om=OM, H0=H0, rhoc0=RHO0 * RAT / (1 + RAT), rhob0=RHO0 / (1 + RAT), xR=(3 * X * M * (1 + RAT) / (4 * math.pi * RHO0)) ** (1 / 3), n=n, nreg=nreg, ntab=nt, expand=expand, spread=spread)
        s.R, s.m = np.array(R, float), np.array(m, float)
        s.q, s.v = np.cumsum(s.m), np.zeros(n) if v is None else np.array(v, float)
        s.E, s.lost, s.vin, s.first = np.zeros(n), np.zeros(n), np.zeros(n), np.array([-1.])
        s.b = .5 * (s.m + np.append(s.m[1:], 0))
        s.j, s.L2 = j, np.full(n, -1.)
        s.streams, s.reg, s.steps = streams, (np.arange(n) < nreg).astype(np.int32), 0

    def go(s, ta, tb):
        if s.streams:
            s.steps += L_.pass_(C.byref(s.p), ta, tb, s.R, s.v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, s.j)
        else:
            s.steps += L_.stick(C.byref(s.p), ta, tb, s.R, s.v, s.m, s.q, s.TD, s.Tw, s.E, s.lost, s.vin, s.first)
        assert np.isfinite(s.R).all()

    def mb(s, r, q, t):
        """ordinary matter inside r, where q of the charge is inside"""
        w, f, qr = float(np.interp(t, s.tt, s.Tw)), r / (r + s.p.ah), s.q[s.p.nreg - 1] if s.p.nreg else 0.
        if s.p.spread:
            c = r * (1 + z_of_t(t))
            far = 4 * math.pi / 3 * s.p.rhob0 * c ** 3
            if s.p.spread == 2:
                return w * s.p.Mb * f * f + (1 - w) * q / s.p.ratio + w * (far - s.p.Mb * np.minimum(1, c / s.p.xR) ** 3)
            return w * s.p.Mb * f * f + far - w * s.p.Mb * np.minimum(1, c / s.p.xR) ** 3
        return w * s.p.Mb * f * f + ((q - w / s.p.X * np.minimum(q, qr)) / s.p.ratio if s.p.ratio < 1e29 else 0)

    def sample(s, rr, t):
        """at fixed radii: push/a0, |v| over circular, push over pull, pull, charge inside"""
        if s.streams:
            k = np.argsort(s.R)
            q = np.interp(rr, s.R[k], np.cumsum(s.m[k]))
            g = G * (q + s.mb(rr, q, t)) / rr ** 2
            lr = np.log(s.R[k])
            j = [np.abs(lr - np.log(r)) < .05 for r in rr]
            sp = np.array([np.sqrt(np.average(s.v[k][i] ** 2, weights=s.m[k][i])) if i.any() else 9e9 for i in j])
            E = np.interp(rr, s.R[k], s.E[k])
        else:
            lr = np.log(s.R)
            q = np.interp(rr ** 3, s.R ** 3, s.q)
            g = G * (q + s.mb(rr, q, t)) / rr ** 2
            sp, E = np.abs(np.interp(np.log(rr), lr, s.v)), np.interp(np.log(rr), lr, s.E)
        return np.array([E, sp / np.sqrt(g * rr), s.p.a0 * s.p.push * E / g, g, q])


def edge(M, foot, y0=Y0):
    """let-go radius: where the law's pull is y0 a0"""
    lo, hi = .1, 1e4
    for _ in range(80):
        r = math.sqrt(lo * hi)
        lo, hi = (r, hi) if law(gb(M, r) / A0[foot]) > y0 else (lo, r)
    return math.sqrt(lo * hi)


def law_charge(M, foot, r):
    """charge of the law's halo inside r"""
    g = gb(M, r)
    return (A0[foot] * law(g / A0[foot]) - g) * r * r / G


def ball(Mtot, tc, zi):
    """1 + delta of a ball in the Hubble flow at zi whose edge turns round at tc under gravity alone"""
    ti, H, rho = t_of_z(zi), Hz(zi), RHO0 * (1 + zi) ** 3

    def turn(d):
        r, t = (Mtot / (4 * math.pi / 3 * rho * (1 + d))) ** (1 / 3), ti
        v = H * r
        ac = lambda r: -G * Mtot / r ** 2 + H0 ** 2 * OL * r
        while t < 1.5 * tc:
            dt = .002 * t
            k = v + .5 * dt * ac(r)
            r += dt * k
            vn = k + .5 * dt * ac(r)
            if vn <= 0:
                return t + dt * v / (v - vn)
            v = vn
            t += dt
        return 9e9
    lo, hi = 1e-3, 30.
    for _ in range(45):
        x = math.sqrt(lo * hi)
        lo, hi = (x, hi) if turn(x) > tc else (lo, x)
    return 1 + math.sqrt(lo * hi)


def cut(Q, n, fine):
    """Q in n shells growing outward, the last one fine times the first"""
    w = fine ** (np.arange(n) / (n - 1))
    return Q * w / w.sum()


def history(foot, M, lim, hist, n1=360, n2=120, zi=20., big=10., fine=100., spread=1, **kw):
    tc, dt, d, X = hist
    ti, tc, dt = t_of_z(zi), tc / TU, dt / TU
    Mt = (1 + RAT) * X * M
    de = ball(Mt, tc, zi) if d == "dense" else 1.
    rho, m1 = RHO0 * (1 + zi) ** 3, cut(RAT * X * M, n1, fine)
    tot, lo, hi = (big - 1) * RAT * X * M, 1., 1.5
    for _ in range(80):
        g = .5 * (lo + hi)
        lo, hi = (g, hi) if m1[-1] * g * (g ** n2 - 1) / max(g - 1, 1e-12) < tot else (lo, g)
    m = np.concatenate([m1, m1[-1] * g ** np.arange(1, n2 + 1)])
    if kw.get("streams"):
        k = kw.pop("each", 6)
        m, n1 = np.repeat(m / k, k), n1 * k
    q = np.cumsum(m) * (1 + RAT) / RAT
    vol = np.where(q <= Mt * (1 + 1e-9), q / de, Mt / de + (q - Mt)) / rho
    R = (vol * 3 / (4 * math.pi)) ** (1 / 3)
    w = lambda t: 0. if t < tc - dt / 2 else 1. if t > tc + dt / 2 else .5 * (1 - math.cos(math.pi * (t - tc + dt / 2) / dt))
    return Run(foot, M, R, m, LIM[lim] if isinstance(lim, str) else lim, w, nreg=n1, X=X, ratio=RAT, lam=H0 ** 2 * OL, v=Hz(zi) * R, tab=(.9 * ti, 1.01 * T0), expand=1, spread=spread, **kw), ti


REAL = [(X, a, g) for X in (20., 60.) for a in (.5, 1.) for g in ((1.5, .3), (3., 1.5), (6., 2.5))]
_tab = {}


def delta_of(ta, zi):
    """1 + mean overdensity at zi, in the Hubble flow, of a shell that turns round at ta"""
    if zi not in _tab:
        t = np.geomspace(t_of_z(10.) / 2, 40 * T0, 60)
        _tab[zi] = np.log(t), np.log([ball(1e12, x, zi) - 1 for x in t])
    return 1 + np.exp(np.interp(np.log(ta), *_tab[zi]))


def grown(foot, M, lim, hist, n1=480, n2=120, zi=40., big=5., fine=100., spread=2, streams=False, each=6, **kw):
    """addendum A1: every shell collapses when the usual growth history says"""
    X, a, (tc, dt) = hist
    tc, dt, ti = tc / TU, dt / TU, t_of_z(zi)
    m = np.concatenate([cut(X * M, n1, fine), np.full(n2, (big - 1) * X * M / n2)])
    if streams:
        m, n1 = np.repeat(m / each, each), n1 * each
    q = np.cumsum(m)
    z = np.clip(-np.log(np.minimum(q / (X * M), 1)) / a, 0, 10)
    de = delta_of(np.array([t_of_z(x) for x in z]) / 2, zi)
    de = np.where(q > X * M, 1 + (de[n1 - 1] - 1) * (q / (X * M)) ** -.6, de)
    R = (3 * q * (1 + RAT) / RAT / (4 * math.pi * RHO0 * (1 + zi) ** 3 * de)) ** (1 / 3)
    assert (np.diff(R) > 0).all()
    w = lambda t: 0. if t < tc - dt / 2 else 1. if t > tc + dt / 2 else .5 * (1 - math.cos(math.pi * (t - tc + dt / 2) / dt))
    return Run(foot, M, R, m, LIM[lim] if isinstance(lim, str) else lim, w, nreg=n1, X=X / RAT, ratio=RAT, lam=H0 ** 2 * OL, v=Hz(zi) * R, tab=(.9 * ti, 1.01 * T0), expand=1, spread=spread, streams=streams, **kw), ti


def verdict(S, rr, R, M, foot):
    """means of the last 0.5 Gyr -> held radius, FORMS, ON THE LAW, A, pulls over the law's"""
    m = S.mean(0)
    held = (S[:, 0].min(0) > 0) & (m[1] < .1) & (np.abs(m[2] - 1) < .1)
    n = len(held) if held.all() else int(np.argmin(held))
    rh = rr[n - 1] if n else 0.
    x = m[3] / (A0[foot] * law(gb(M, rr) / A0[foot]))
    return rh, rh >= R / 4 * .999, bool((np.abs(x[rr <= R / 2 * 1.001] - 1) < .1).all()), m[4][-1] / law_charge(M, foot, R), x


def follow(s, t, M, foot, y0=Y0, last=.5):
    """run to today, 26 moments over the last 0.5 (last) Gyr"""
    R = edge(M, foot, y0)
    rr = np.unique(np.concatenate([np.geomspace(2., R, 40), [R / 4, R / 2]]))
    te = T0 - last / TU
    track = []
    for tt in np.append(np.arange(1., te * TU, 1.) / TU, te):
        s.go(t, tt)
        t = tt
        track.append((t * TU, np.interp(R, np.sort(s.R), np.cumsum(s.m[np.argsort(s.R)])) / law_charge(M, foot, R)))
    S = [s.sample(rr, t)]
    for tt in np.linspace(te, T0, 26)[1:]:
        s.go(t, tt)
        t = tt
        S.append(s.sample(rr, t))
    return rr, R, np.array(S), np.array(track)

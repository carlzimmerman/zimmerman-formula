"""STO1B, from GWP14B's file (new: still, the line for rest as a share of the round speed; 0 = clause off). GWP14B: round clusters and groups with the law of meetings (meet.h). From GWP9B's model.py. See PLAN.md"""
import ctypes as C, os, subprocess
import numpy as np
from scipy.integrate import quad
HERE = os.path.dirname(os.path.abspath(__file__))
EXT = os.path.join(HERE, '..', '..', '_external_data', 'sto1b')
OLD = os.path.join(HERE, '..', '..', '_external_data', 'gwp14b')
LIB, SRC = os.path.join(EXT, 'shell.so'), os.path.join(HERE, 'shell.c')
if not os.path.exists(LIB) or os.path.getmtime(LIB) < max(os.path.getmtime(SRC), os.path.getmtime(os.path.join(HERE, 'meet.h'))):
    subprocess.check_call(['/usr/bin/clang', '-O3', '-mcpu=native', '-shared', '-o', LIB, SRC])
lib = C.CDLL(LIB)


class P(C.Structure):
    _fields_ = [(n, C.c_double) for n in 'G a0 OmL H0 Om rhoc0 eps d0fac d0const j rmin Mt Rb0 Hobs eta t0 t1 dtmax k wb wid seed q still'.split()] + \
               [(n, C.c_int) for n in 'push body cosmo grav nohand st0 law cancel rdir both0 allfree'.split()]


KPC, GYR, MS = 3.0856776e19, 3.15576e16, 1.98841e30
G = 6.6743e-11 * MS * 1e12 / KPC ** 3 * GYR ** 2
A0 = {f: a * GYR ** 2 / KPC for f, a in (('canonical', 9.3603e-11), ('alt', 1.1312e-10))}
h = .674; H0 = 100 * h * 1e3 / (KPC * 1e3) * GYR
Ob = .0224 / h ** 2; Om = Ob * 6.41; OL = 1 - Om
RC = 3 * H0 ** 2 / (8 * np.pi * G)
H = lambda z: H0 * np.sqrt(Om * (1 + z) ** 3 + OL)
age = lambda z: 2 / (3 * H0 * np.sqrt(OL)) * np.arcsinh(np.sqrt(OL / Om) * (1 + z) ** -1.5)
grow = lambda z: H(z) / H0 * quad(lambda a: (a * H(1 / a - 1) / H0) ** -3, 0, 1 / (1 + z))[0]
KIND = {'XCOP': (.06, [20, 30, 50, 70, 100, 150, 200, 300, 400, 500, 600, 700, 1000, 1200, 2000],
                 [.276, .462, .799, 1.158, 1.812, 3.242, 5.152, 10.11, 16.42, 23.87, 32.04, 40.81, 68.18, 86.41, 144.0]),
        'CLASH': (.35, [20, 30, 50, 70, 100, 150, 200, 300, 400, 500, 600, 2000],
                  [.260, .509, 1.140, 1.940, 3.407, 6.154, 9.361, 18.09, 28.86, 41.31, 55.42, 184.7])}
RAD = np.array([50, 100, 150, 200, 300, 500, 700, 1000.])
Klaw = lambda b: 2 * b / (b + np.sqrt(b * b + 4 * b))


def body_table(kind):
    _, x, y = KIND[kind]; lx, ly = np.log(x), np.log(y); g = np.linspace(0, 2000, 16001); g[0] = 1e-9
    s = (ly[1] - ly[0]) / (lx[1] - lx[0]); l = np.log(g)
    return np.exp(np.where(l < lx[0], ly[0] + s * (l - lx[0]), np.interp(l, lx, ly))) / y[-1]


TH = np.linspace(1e-3, np.pi, 400001); DL = .6 * (.75 * (TH - np.sin(TH))) ** (2 / 3)


def start(M, dlin, t):
    th = np.interp(dlin, DL, TH); B = t / (th - np.sin(th)); A = np.cbrt(G * M * B * B)
    return A * (1 - np.cos(th)), A / B * np.sin(th) / (1 - np.cos(th))


ptr = lambda a: a.ctypes.data_as(C.POINTER(C.c_double))


VK = GYR / KPC * 1e3                                    # 1 km/s in kpc/Gyr
CMG = 2.0891e-10 * 1e12                                 # 1 cm^2/g in kpc^2 / 1e12 Msun
SETTING = dict(k=500., q=.15, wb=900.)   # k: the page's K in cm^2/g (at 200 km/s); q share lost at a touch; w_b in km/s
rate = lambda k, law: k * CMG * (200 * VK if law else 1.)


def call(p, r, v, m, L, ro, vo, mo, f, ts, R=RAD):
    """eng, per snapshot: motion, gravity, field energy, warmth, freed, calm share inside 300 kpc, inside the last radius, free share of all that has turned, depth at 100 kpc, at the centre
    led: warmth, freed, soft meetings, breakings, meetings of unequal shells, breakings on a free one, share of the fallen charge that got its sideways motion, warmth of the breakings (eng's warmth holds both)"""
    ns, nr = len(ts), len(R); K, b = np.zeros((ns, nr)), np.zeros((ns, nr)); mb, tt, st = np.zeros(ns), np.zeros(len(r)), np.zeros(4); call.eng = np.zeros((ns, 10)); call.f = np.zeros(len(r)); call.led = np.zeros(8)
    ts, R = np.asarray(ts, float), np.asarray(R, float)
    lib.run(C.byref(p), len(r), ptr(r), ptr(v), ptr(m), ptr(L), len(ro), ptr(ro), ptr(vo), ptr(mo), ptr(f), ns, ptr(ts), nr, ptr(R),
            ptr(K), ptr(b), ptr(mb), ptr(tt), ptr(st), ptr(call.eng), ptr(call.f), ptr(call.led))
    a, c = (np.array((C.c_double * 16).in_dll(lib, x)) for x in ('MV', 'MT')); call.mov = np.where(c > 0, a / np.maximum(c, 1e-300), -1.)[:min(nr, 16)]; call.rest = C.c_long.in_dll(lib, 'REST').value
    return K, b, mb, tt, st


def edges(M0, n):
    """three quarters of the shells, all equal, hold M0 (what has fallen in by the end); the rest, equal too, holds 5 M0"""
    a = int(.75 * n); return np.concatenate([M0 * (np.arange(a + 1) / a), np.linspace(M0, 6 * M0, n - a + 1)[1:]])


def cluster(kind, foot, e, k=0., wb=1e30, j=.35, push=1, eps=.003, y0=.08, d0const=0., n=20000, no=4000, eta=.05, full=False, table=None, Mt=None, R=RAD, z=None, ts=None, seed=1, wid=.05, nohand=0, rawm=0, law=2, q=.15, cancel=0, rdir=0, both0=0, allfree=0, still=0., Rb0=None, dtmax=.02, rmin=10.):
    """k in cm^2/g, w_b in km/s. Returns K, b (snapshots x radii), body mass, turn times, stats."""
    z = KIND[kind][0] if z is None else z; Rb0 = Rb0 if Rb0 else 2000. if Mt is None else 2000 * (Mt / KIND['XCOP'][2][-1]) ** (1 / 3); Mt = KIND[kind][2][-1] if Mt is None else Mt; M0 = 6.41 * Mt; t0, t1 = age(30), age(z); fac = grow(30) / grow(z)
    def mk(n, share):
        E = edges(M0, n); M = .5 * (E[1:] + E[:-1]); r, v = start(M, fac * 1.686 * np.maximum(M / M0, .02) ** -e, t0)
        m = np.diff(E) * share; a = int(.75 * n)
        if not rawm: m[:a] = m[0]; m[a:] = m[-1]   # equal to the last digit
        return r, v, m
    r, v, m = mk(n, 5.41 / 6.41); ro, vo, mo = mk(no, 1 / 6.41); L = np.zeros(n)
    p = P(G, A0[foot], OL, H0, Om, RC * Ob * 5.41, eps, y0 / (1 + y0), d0const, j, rmin, Mt, Rb0, H(z), eta, t0, t1, dtmax, rate(k, law), wb * VK, wid, seed, q, still, push, 1, 1, 1, nohand, 0, law, cancel, rdir, both0, allfree)
    o = call(p, r, v, m, L, ro, vo, mo, body_table(kind) if table is None else table, np.linspace(t1 - 2, t1, 101) if ts is None else ts, R)
    return o + ((r, v, m, L),) if full else o


def ball(foot='canonical', M=100., Rb=700., k=0., wb=1e30, n=4000, T=8., eta=.05, j=.35, seed=1, dt=.02, wid=.05, nohand=0, law=2, q=.15):
    """lone ball at rest, no expansion, no ordinary matter; rmin 1 kpc; shells of equal charge"""
    x = np.arange(n + 1) / n; u = .5 * (x[1:] + x[:-1]); m = np.full(n, M / n); r = Rb * u ** (2 / 3); L = j * np.sqrt(G * M * u * r)
    p = P(G, A0[foot], OL, H0, Om, 0., .003, 0., .08 / 1.08, j, 1., 1., 0., H0, eta, 0., T, dt, rate(k, law), wb * VK, wid, seed, q, 0., 1, 0, 0, 1, nohand, 1, law, 0, 0, 0, 0)
    call(p, r, np.zeros(n), m, L, np.zeros(1) + 1e7, np.zeros(1), np.zeros(1), np.zeros(16001), np.linspace(0, T, 401)); return call.eng.copy(), call.led.copy()

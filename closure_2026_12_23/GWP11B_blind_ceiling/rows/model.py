"""GWP11B: round cluster of GWP9B with a ceiling on the push (xch.h). See PLAN.md"""
import ctypes as C, os, subprocess
import numpy as np
from scipy.integrate import quad
HERE = os.path.dirname(os.path.abspath(__file__))
EXT = os.path.join(HERE, '..', '..', '..', '_external_data', 'gwp11b')
LIB, SRC = os.path.join(EXT, 'shell_rows.so'), os.path.join(HERE, 'shell.c')
if not os.path.exists(LIB) or os.path.getmtime(LIB) < max(os.path.getmtime(SRC), os.path.getmtime(os.path.join(HERE, 'xch.h'))):
    subprocess.check_call(['/usr/bin/clang', '-O3', '-ffast-math', '-mcpu=native', '-shared', '-o', LIB, SRC])
lib = C.CDLL(LIB)
lib.push_E.restype = C.c_double; lib.push_E.argtypes = [C.c_double] * 3; lib.scz.restype = C.c_double


class P(C.Structure):
    _fields_ = [(n, C.c_double) for n in 'G a0 OmL H0 Om rhoc0 eps d0fac d0const tau j rmin Mt Rb0 Hobs eta t0 t1 win dtmax sc swin ex tx seed yf wid'.split()] + \
               [(n, C.c_int) for n in 'push body cosmo grav l2 nmin sline fall nopay nothrow free st0 sab thr'.split()]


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
def call(p, r, v, m, L, ro, vo, mo, f, ts, R=RAD):
    ns, nr = len(ts), len(R); K, b = np.zeros((ns, nr)), np.zeros((ns, nr)); mb, tt, st = np.zeros(ns), np.zeros(len(r)), np.zeros(4); S = np.zeros((ns, nr)); fs, fE = np.zeros(len(r)), np.zeros(len(r)); call.eng = np.zeros((ns, 12)); call.f = np.zeros(len(r)); call.led = np.zeros(6)
    ts, R = np.asarray(ts, float), np.asarray(R, float)
    lib.run(C.byref(p), len(r), ptr(r), ptr(v), ptr(m), ptr(L), len(ro), ptr(ro), ptr(vo), ptr(mo), ptr(f), ns, ptr(ts), nr, ptr(R),
            ptr(K), ptr(b), ptr(mb), ptr(tt), ptr(st), ptr(S), ptr(fs), ptr(fE), ptr(call.eng), ptr(call.f), ptr(call.led))
    return K, b, mb, tt, st, S / VK, fs / VK, fE


def edges(M0, n):
    a = int(.75 * n); return np.concatenate([M0 * (np.arange(a + 1) / a) ** 1.5, np.linspace(M0, 6 * M0, n - a + 1)[1:]])


def cluster(kind, foot, tau, j, e, push=1, eps=.003, y0=.08, d0const=0., n=12000, no=3000, eta=.1, full=False, table=None, sc=250., l2=3, nmin=4, sline=0, swin=.05, ex=8., Mt=None, R=RAD, z=None, vwin=.05, ts=None, fall=1, tx=1., seed=1, nopay=0, nothrow=0, free=1, yf=1., wid=1.1, sab=0, thr=0):
    """tau 0 = no loss. Returns K, b (snapshots x radii), body mass, turn times, stats."""
    z = KIND[kind][0] if z is None else z; Rb0 = 2000. if Mt is None else 2000 * (Mt / KIND['XCOP'][2][-1]) ** (1 / 3); Mt = KIND[kind][2][-1] if Mt is None else Mt; M0 = 6.41 * Mt; t0, t1 = age(30), age(z); fac = grow(30) / grow(z)
    def mk(n, share):
        E = edges(M0, n); M = .5 * (E[1:] + E[:-1]); r, v = start(M, fac * 1.686 * np.maximum(M / M0, .02) ** -e, t0)
        return r, v, np.diff(E) * share
    r, v, m = mk(n, 5.41 / 6.41); ro, vo, mo = mk(no, 1 / 6.41); L = np.zeros(n)
    p = P(G, A0[foot], OL, H0, Om, RC * Ob * 5.41, eps, y0 / (1 + y0), d0const, tau, j, 10., Mt, Rb0, H(z), eta, t0, t1, vwin, .02, sc * VK, swin, ex, tx, seed, yf, wid, push, 1, 1, 1, l2, nmin, sline, fall, nopay, nothrow, free, 0, sab, thr)
    o = call(p, r, v, m, L, ro, vo, mo, body_table(kind) if table is None else table, np.linspace(t1 - 2, t1, 101) if ts is None else ts, R)
    return o + ((r, v, m, L),) if full else o


def ball(foot='canonical', M=.5, Rb=300., sc=150., tau=0., n=4000, T=8., eta=.05, nopay=0, j=.35, free=1, seed=1, dt=.02, yf=1., wid=1.1, sab=0, thr=0):
    """lone ball at rest, no expansion, no ordinary matter; rmin 1 kpc"""
    x = (np.arange(n + 1) / n) ** 1.5; u = .5 * (x[1:] + x[:-1]); m = M * np.diff(x); r = Rb * u ** (2 / 3); L = j * np.sqrt(G * M * u * r)
    p = P(G, A0[foot], OL, H0, Om, 0., .003, 0., .08 / 1.08, tau, j, 1., 1., 0., H0, eta, 0., T, .05, dt, sc * VK, .05, 8., 1., seed, yf, wid, 1, 0, 0, 1, 3, 4, 0, 0, nopay, 0, free, 1, sab, thr)
    call(p, r, np.zeros(n), m, L, np.zeros(1) + 1e7, np.zeros(1), np.zeros(1), np.zeros(16001), np.linspace(0, T, 401)); return call.eng.copy(), call.led.copy()


VSTAR = {f: a / (10 * 6.41 * H0) / VK for f, a in A0.items()}                       # km/s today
SET = {'own': lambda f: VSTAR[f] / 2 ** .5, 'scaled': lambda f: .3094 * VSTAR[f]}

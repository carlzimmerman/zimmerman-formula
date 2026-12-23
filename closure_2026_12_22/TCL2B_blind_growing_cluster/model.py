"""TCL2 blind second program: the round model of section 2 (C in shell.c).
CHOICES made before any score was seen (2026-12-23):
 1. M_t = last value of the table (144.0 / 184.7), so M0 = 923 / 1184 (1e12 Msun).
 2. Start: exact growing ball solution (cycloid) at z 30 whose linear excess is the page's one carried back with the
    linear growth factor; a plain linear start would be wrong where the excess at z 30 reaches 0.3 to 0.7.
 3. Cold shells: 3/4 of them inside M0, M = M0 u^1.5 (finer to the middle), the rest even in mass out to 6 M0.
 4. A shell feels half its own mass. K(r) of a run = G M_c(<r)/(a0 r^2), mean density not taken off (as in real clusters).
 5. 'First turns round' = first change of v from out to in; 'innermost point' = first change back at r < 0.9 of the
    turning radius (guard against flicker), or the bounce at 10 kpc. The loss of v acts on every cold shell at all times.
 6. Body below 20 kpc: power law of the first two points. Outside R_b: all of it. No cap at M_t.
 7. Controls: no push AND no loss (18 runs), read with each footing's own a0.
 8. Kindest case = the j, e with the mildest word, among those the lowest C; same j and e for both cluster kinds.
 9. Statistic: own errors, draws and floors as in the earlier blind TCL1 A1 program; count of clusters: k - k_run > 2 own.
10. CLASH 'stars twice as heavy' doubles ALL ordinary matter (no split in its table).
11. Rows with new runs stay at the kindest j, e of the (tau, footing); for the statistic-only rows the
    kindest case is sought afresh.
12. Sabotage (e): D0 = 10 at all times, tau none, e 0.4, all j.
13. Lane word 'LEFT OPEN' names every tau that is not SHUT.
"""
import ctypes as C, os, subprocess
import numpy as np
from scipy.integrate import quad
HERE = os.path.dirname(os.path.abspath(__file__))
EXT = os.path.join(HERE, '..', '..', '_external_data', 'tcl2b')
LIB, SRC = os.path.join(EXT, 'shell.so'), os.path.join(HERE, 'shell.c')
if not os.path.exists(LIB) or os.path.getmtime(LIB) < os.path.getmtime(SRC):
    subprocess.check_call(['/usr/bin/clang', '-O3', '-ffast-math', '-mcpu=native', '-shared', '-o', LIB, SRC])
lib = C.CDLL(LIB)
lib.push_E.restype = C.c_double; lib.push_E.argtypes = [C.c_double] * 3


class P(C.Structure):
    _fields_ = [(n, C.c_double) for n in 'G a0 OmL H0 Om rhoc0 eps d0fac d0const tau j rmin Mt Rb0 Hobs eta t0 t1 win dtmax'.split()] + \
               [(n, C.c_int) for n in 'push body cosmo grav'.split()]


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


def call(p, r, v, m, L, ro, vo, mo, f, ts, R=RAD):
    ns, nr = len(ts), len(R); K, b = np.zeros((ns, nr)), np.zeros((ns, nr)); mb, tt, st = np.zeros(ns), np.zeros(len(r)), np.zeros(4)
    ts, R = np.asarray(ts, float), np.asarray(R, float)
    lib.run(C.byref(p), len(r), ptr(r), ptr(v), ptr(m), ptr(L), len(ro), ptr(ro), ptr(vo), ptr(mo), ptr(f), ns, ptr(ts), nr, ptr(R),
            ptr(K), ptr(b), ptr(mb), ptr(tt), ptr(st))
    return K, b, mb, tt, st


def edges(M0, n):
    a = int(.75 * n); return np.concatenate([M0 * (np.arange(a + 1) / a) ** 1.5, np.linspace(M0, 6 * M0, n - a + 1)[1:]])


def cluster(kind, foot, tau, j, e, push=1, eps=.003, y0=.08, d0const=0., n=12000, no=3000, eta=.1, full=False, table=None):
    """tau 0 = no loss. Returns K, b (snapshots x radii), body mass, turn times, stats."""
    z = KIND[kind][0]; Mt = KIND[kind][2][-1]; M0 = 6.41 * Mt; t0, t1 = age(30), age(z); fac = grow(30) / grow(z)
    def mk(n, share):
        E = edges(M0, n); M = .5 * (E[1:] + E[:-1]); r, v = start(M, fac * 1.686 * np.maximum(M / M0, .02) ** -e, t0)
        return r, v, np.diff(E) * share
    r, v, m = mk(n, 5.41 / 6.41); ro, vo, mo = mk(no, 1 / 6.41); L = np.zeros(n)
    p = P(G, A0[foot], OL, H0, Om, RC * Ob * 5.41, eps, y0 / (1 + y0), d0const, tau, j, 10., Mt, 2000., H(z), eta, t0, t1, .05, .02, push, 1, 1, 1)
    o = call(p, r, v, m, L, ro, vo, mo, body_table(kind) if table is None else table, np.linspace(t1 - 2, t1, 101))
    return o + ((r, v, m, L),) if full else o

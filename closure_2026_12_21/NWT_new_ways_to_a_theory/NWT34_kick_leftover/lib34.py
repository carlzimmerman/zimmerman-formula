"""NWT34 library: background, mean accretion histories, small-lump walks, baryons, and the call to shell34.c.
Cold dark energy feels Newton's pull only; a0 does not enter.  Units kpc, km/s, Msun, time kpc/(km/s) (1 = 0.9778 Gyr)."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import ctypes as ct, math, subprocess, hashlib
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); CACHE = os.path.join(HERE, "cache"); os.makedirs(CACHE, exist_ok=True)
G = 4.30091e-6; HUB = 0.674; H0 = 100 * HUB / 1000.0; OM = 0.315; OL = 1 - OM; OB = 0.02237 / HUB ** 2; OC = OM - OB
QB = OB / OC; FB = OB / OM; S8, NS = 0.811, 0.965; GYR = 0.977792; DC = 1.686
RHOC = 3 * H0 ** 2 / (8 * math.pi * G); RHOM = OM * RHOC            # Msun/kpc^3
MGRID = [1e10, 3e10, 1e11, 3e11, 1e12, 3e12, 1e13, 3e13, 1e14, 3e14, 1e15, 2e15]
VKS = [200., 300., 400., 500., 550., 600., 700., 800., 1000.]; MMINS = [1e10, 1e11, 1e12]; ZKS = [0.3, 0.5, 1., 1.5, 2., 3.]
TAUS = [3., 5., 10., 15., 20., 30., 50.]; ZOUT = [0., 1., 2.]; RADII = [10., 30., 100., 300.]
# ---------------------------------------------------------------- background
def E(z): return np.sqrt(OM * (1 + np.asarray(z, float)) ** 3 + OL)
def t_of_a(a): return 2 / (3 * H0 * math.sqrt(OL)) * np.arcsinh(math.sqrt(OL / OM) * np.asarray(a, float) ** 1.5)
def a_of_t(t): return (OM / OL) ** (1 / 3) * np.sinh(1.5 * math.sqrt(OL) * H0 * np.asarray(t, float)) ** (2 / 3)
def _D(a): return 2.5 * OM * math.sqrt(OM / a ** 3 + OL) * quad(lambda x: (x / (OM + OL * x ** 3)) ** 1.5, 0, a)[0]
_ag = np.concatenate([np.logspace(-3, 0, 400), np.logspace(0.01, 1.5, 100)]); _Dg = np.array([_D(a) for a in _ag])
def D(a): return np.interp(a, _ag, _Dg)                              # D -> a at early times
D0 = float(_Dg[399])
def a_of_D(d): return np.interp(d, _Dg, _ag, right=np.inf)
# ---------------------------------------------------------------- sigma(M), Eisenstein-Hu no-wiggle
def _T(k):                                                           # k in h/Mpc
    om, ob = OM * HUB ** 2, OB * HUB ** 2; s = 44.5 * math.log(9.83 / om) / math.sqrt(1 + 10 * ob ** 0.75)
    al = 1 - 0.328 * math.log(431 * om) * OB / OM + 0.38 * math.log(22.3 * om) * (OB / OM) ** 2
    ge = OM * HUB * (al + (1 - al) / (1 + (0.43 * k * HUB * s) ** 4)); q = k * (2.7255 / 2.7) ** 2 / ge
    L = np.log(2 * math.e + 1.8 * q); return L / (L + (14.2 + 731 / (1 + 62.5 * q)) * q * q)
_k = np.logspace(-4, 3.5, 6000); _Pk = _k ** NS * _T(_k) ** 2
def _sigR(R):
    x = _k * R; W = 3 * (np.sin(x) - x * np.cos(x)) / x ** 3; W = np.where(x < 1e-2, 1 - x * x / 10, W)
    return math.sqrt(np.trapz(_Pk * W * W * _k ** 3, np.log(_k)))
_nrm = S8 / _sigR(8.0); _lm = np.linspace(math.log(1e5), math.log(1e18), 300)
_sg = np.array([_nrm * _sigR((3 * math.exp(l) * HUB / (4 * math.pi * RHOM * 1e9 / HUB ** 2)) ** (1 / 3)) for l in _lm])
def sig(M): return np.interp(np.log(M), _lm, _sg)
def Sv(M): return sig(M) ** 2
def M_of_S(S): return np.exp(np.interp(-np.asarray(S), -_sg ** 2, _lm))
# ---------------------------------------------------------------- mean accretion history (Correa et al. 2015) and d0(M)
_dDdz0 = (float(D(1 / 1.001)) - D0) / 0.001 / D0
def mah(M0):
    l = math.log10(M0); zf = -0.0064 * l * l + 0.0237 * l + 1.8837; q = 4.137 * zf ** -0.9476
    f = 1 / math.sqrt(Sv(M0 / q) - Sv(M0)); return (1.686 * math.sqrt(2 / math.pi) * _dDdz0 + 1) * f, -f
def Mz(M0, z): al, be = mah(M0); return M0 * (1 + z) ** al * np.exp(be * np.asarray(z, float))
ZQ = np.array([0., .2, .5, 1., 1.5, 2., 3., 5.])                     # nodes of q(z): shell of mass q(z) M(z) falls in at z
def d0_of_M(M0, M, q=np.ones(8)):
    z = np.linspace(0, 25, 8001); lM = np.log(Mz(M0, z)) + np.interp(np.log1p(z), np.log1p(ZQ), np.log(q)); lM = np.minimum.accumulate(lM)
    M = np.asarray(M, float); zc = np.interp(-np.log(M), -lM, z); d_in = DC * D0 / D(1 / (1 + zc)); M0 = M0 * q[0]
    S0 = Sv(M0); s = np.clip(S0 - Sv(M), 0, None); mu = DC * s / S0
    d_out = DC - np.sqrt(mu ** 2 + 8 / math.pi * s * (1 - s / S0)); return np.where(M <= M0, d_in, d_out)
def ctarget(M, z=0.):                                               # Dutton & Maccio 2014, M200c
    a = 0.520 + (0.905 - 0.520) * math.exp(-0.617 * z ** 1.21); b = -0.101 + 0.026 * z
    return 10 ** (a + b * math.log10(max(M, 1.) * HUB / 1e12))
def mnfw(x): return np.log(1 + x) - x / (1 + x)
def r200(M, z=0.): return (3 * M / (4 * math.pi * 200 * RHOC * E(z) ** 2)) ** (1 / 3)
def v200(M, z): return np.sqrt(G * M / r200(M, z))
# ---------------------------------------------------------------- exact growing-mode start
def start(M, d0, ti):
    """r, v at ti, turnaround time and radius for enclosed total mass M (arrays); 2E = -(5/3) A Om H0^2 x^2, A = d0/D0."""
    A = d0 / D0; x = (2 * G * M / (OM * H0 ** 2)) ** (1 / 3); e2 = -(5 / 3) * A * OM * H0 ** 2 * x * x; L = OL * H0 ** 2
    r = np.empty_like(M); u, w = np.polynomial.legendre.leggauss(40); u = 0.5 * (u + 1); w = 0.5 * w
    def tr(r_):                                                      # time to reach r_: s = r^(3/2) removes the root at 0
        s = r_[:, None] ** 1.5 * u; rr = s ** (2 / 3)
        f = (2 / 3) / np.sqrt(2 * G * M[:, None] + e2[:, None] * rr + L * rr ** 3); return (f * w).sum(1) * r_ ** 1.5
    lo = 0.3 * x * a_of_t(ti); hi = 1.3 * x * a_of_t(ti)
    for _ in range(60): mid = 0.5 * (lo + hi); g = tr(mid) < ti; lo = np.where(g, mid, lo); hi = np.where(g, hi, mid)
    r = 0.5 * (lo + hi); v = np.sqrt(2 * G * M / r + e2 + L * r * r)
    f3 = lambda r_: 2 * G * M + e2 * r_ + L * r_ ** 3                # turnaround: first root
    rmin = np.sqrt(np.clip(-e2, 0, None) / (3 * L)); bound = (e2 < 0) & (f3(rmin) < 0)
    lo = r.copy(); hi = rmin.copy()
    for _ in range(80): mid = 0.5 * (lo + hi); g = f3(mid) > 0; lo = np.where(g, mid, lo); hi = np.where(g, hi, mid)
    rta = np.where(bound, 0.5 * (lo + hi), 1e30); tta = np.full(len(M), 1e30)
    uu = np.sin(0.5 * math.pi * u); ww = 0.5 * math.pi * np.cos(0.5 * math.pi * u) * w
    for i in np.where(bound)[0]:
        R = rta[i]; s = uu * R; fs = (2 * G * M[i] / s + e2[i] + L * s * s); tta[i] = np.sum(ww * R / np.sqrt(np.clip(fs, 1e-30, None)))
    return r, v, tta, rta
# ---------------------------------------------------------------- C code
class Par(ct.Structure):
    _fields_ = [(k, ct.c_double) for k in "G H0 OL Om eps epsc eta l0 dl xwall qb".split()] + [(k, ct.c_int32) for k in "n ng nstep btab kick1 nout wall ncold".split()]
def _lib():
    src = open(os.path.join(HERE, "shell34.c"), "rb").read(); so = os.path.join(CACHE, "s34_" + hashlib.sha1(src).hexdigest()[:10] + ".so")
    if not os.path.exists(so):
        tmp = so + f".{os.getpid()}"; subprocess.run(["cc", "-O3", "-ffast-math", "-march=native", "-shared", "-fPIC", "-o", tmp, os.path.join(HERE, "shell34.c"), "-lm"], check=True); os.replace(tmp, so)
    return ct.CDLL(so)
LIB = _lib()
def _p(a): return None if a is None else a.ctypes.data_as(ct.c_void_p)
class Lump:
    """one final mass M0, one seed: start, tangential speeds, no-kick run, baryon table."""
    def __init__(s, M0, seed=1, N=6000, k0=0.3, p=0.0, dtmax=0.025, dlnt=0.008, ng=800, eta=0.05, box=30., epsc=0., galaxy=True, zi=60., q=None):
        q = np.ones(8) if q is None else np.asarray(q, float); s.q = q
        s.M0, s.seed, s.N, s.eta, s.ng, s.epsc, s.galaxy = M0, seed, N, eta, ng, epsc, galaxy
        g = np.concatenate([np.linspace(math.log(1e-6), 0, 4001), np.linspace(0, math.log(box), 1001)[1:]])
        w = np.where(g <= 0, np.exp(0.3 * g), 0.5); cum = np.concatenate([[0], np.cumsum(0.5 * (w[1:] + w[:-1]) * np.diff(g))]); cum /= cum[-1]
        Me = M0 * np.exp(np.interp(np.arange(N + 1) / N, cum, g)); Me[0] = 0.0; s.Mt = 0.5 * (Me[1:] + Me[:-1]); s.m = np.diff(Me) * OC / OM
        s.d0 = d0_of_M(M0, s.Mt, q); ti = float(t_of_a(1 / (1 + zi))); s.r0, s.v0, s.tta, s.rta = start(s.Mt, s.d0, ti)
        rng = np.random.default_rng(1000 + seed); s.rng_seed = seed
        kap = k0 * np.minimum(s.Mt / M0, 1.0) ** p; gg = rng.normal(size=(2, N)); s.vtx = kap * np.sqrt(G * s.Mt / s.rta) * np.hypot(gg[0], gg[1]); s.cph0 = np.cos(2 * math.pi * rng.random(N))
        t0 = float(t_of_a(1.0)); T = [ti]
        marks = [float(t_of_a(1 / (1 + z))) for z in (3., 2., 1.5, 1., .5, .3, 0.)]
        while T[-1] < t0 * (1 - 1e-12):
            d = min(dlnt * T[-1], dtmax / GYR); nx = T[-1] + d; mk = [m for m in marks if m > T[-1] * (1 + 1e-12)][0]
            if nx > mk * (1 - 1e-9): nx = mk
            elif T[-1] + 2 * d > mk: nx = 0.5 * (T[-1] + mk)
            T.append(nx)
        s.t = np.array(T); s.a = a_of_t(s.t); s.z = 1 / s.a - 1; s.ns = len(T) - 1
        s.R0 = r200(M0); s.eps = 0.002 * s.R0; s.xw = (3 * M0 * box / (4 * math.pi * RHOM)) ** (1 / 3)
        rmax = max(1.6 * s.xw, 6000.); s.l0 = math.log(0.5 * s.eps); s.dl = (math.log(rmax) - s.l0) / (ng - 1); s.rg = np.exp(s.l0 + s.dl * np.arange(ng))
        s.to1 = np.array([float(t_of_a(1 / (1 + z))) for z in ZOUT]); s.to0 = 0.95 * s.to1
        s.Mb = None; s.wall = 1; s.ncold = 0
    def live(s):
        """add unkicked baryon twins (live baryons): the first ncold shells stay the cold ones."""
        n = s.N; s.ncold = n; s.m = np.concatenate([s.m, s.m * QB]); 
        for k in ("r0", "v0", "tta", "rta", "Mt", "d0"): setattr(s, k, np.concatenate([getattr(s, k)] * 2))
        s.vtx = np.concatenate([s.vtx, s.vtx]); s.cph0 = np.concatenate([s.cph0, -s.cph0]); s.N = 2 * n; return s
    def run(s, vk=0., Mmin=0., kick1=0, tk=None, vsub=None, mode=None, mu=None, cph=None, table=False, energy=False):
        N, ng, ns = s.N, s.ng, s.ns; pr = Par(G, H0, OL, OM, s.eps, s.epsc, s.eta, s.l0, s.dl, s.xw, 0.0 if s.Mb is not None or s.ncold else QB, N, ng, ns, int(s.Mb is not None), int(kick1), len(ZOUT), int(s.wall), s.ncold)
        x = s.r0.copy(); y = np.zeros(N); vx = s.v0.copy(); vy = np.zeros(N); z0 = np.zeros(N)
        tk = np.full(N, 1e30) if tk is None else np.ascontiguousarray(tk, float); vsub = z0 if vsub is None else np.ascontiguousarray(vsub, float)
        mode = np.zeros(N, np.int32) if mode is None else np.ascontiguousarray(mode, np.int32); mu = z0 if mu is None else mu; cph = z0 if cph is None else cph
        Ma = np.empty((len(ZOUT), ng)); rs = np.empty((len(ZOUT), N)); tab = np.empty((ns + 1, ng)) if table else None; kd = np.zeros(N, np.int32); tkk = np.full(N, -1.0)
        tw = np.full(N, -1.0); uw = np.zeros(N); led = np.zeros(3); Et = np.zeros(2 * ns) if energy else None; nsub = ct.c_int64()
        R2 = getattr(s, "R2", np.zeros(ns + 1)); M2 = getattr(s, "M2", np.zeros(ns + 1))
        LIB.run34(ct.byref(pr), _p(s.t), _p(x), _p(y), _p(vx), _p(vy), _p(s.m), _p(s.tta), _p(s.rta), _p(s.vtx), _p(s.cph0), _p(tk), _p(vsub), _p(mode),
                  ct.c_double(vk), ct.c_double(Mmin), _p(mu), _p(cph), _p(s.Mb), _p(R2), _p(M2), _p(s.to0), _p(s.to1), _p(Ma), _p(rs), _p(tab), _p(kd), _p(tkk), _p(tw), _p(uw), _p(led), _p(Et), ct.byref(nsub))
        return dict(M=Ma, r=rs, tab=tab, kicked=kd, tkick=tkk, tw=tw, uw=uw, led=led, E=Et, nsub=nsub.value)
    def so(s, Mtot, z, Del):
        """radius and mass where the mean density is Del x critical (outermost crossing)."""
        rho = Mtot / (4 / 3 * math.pi * s.rg ** 3) / (RHOC * float(E(z)) ** 2); i = np.where(rho > Del)[0]
        if len(i) == 0: return 0.0, 0.0
        i = i[-1]; f = math.log(rho[i] / Del) / math.log(rho[i] / rho[i + 1]); r = s.rg[i] * math.exp(f * s.dl); return r, 4 / 3 * math.pi * r ** 3 * Del * RHOC * float(E(z)) ** 2
    def track(s, tab, fac):
        R = np.zeros(s.ns + 1); M = np.zeros(s.ns + 1)
        for j in range(s.ns + 1): R[j], M[j] = s.so(tab[j] * fac if np.isscalar(fac) else tab[j] + fac[j], s.z[j], 200.)
        k = 7; pad = np.pad(M, k // 2, mode="edge"); M = np.maximum.accumulate(np.median(np.lib.stride_tricks.sliding_window_view(pad, k), 1)); return np.where(M > 0, r200(np.maximum(M, 1.), s.z), 0.), M
    def prepare(s):
        """no-kick run with baryons following the cold part, then the baryon table and the reference no-kick run."""
        s.pure = s.run(table=True, energy=True); s.R2, s.M2 = s.track(s.pure["tab"], 1 + QB)
        if s.galaxy:
            tab = np.empty_like(s.pure["tab"])
            lf = np.interp(np.log10(np.maximum(s.M2, 1.)), [10, 11, 12, math.log10(3e12), 13, 14, 15], np.log10([1e-3, 5e-3, .03, .03, .012, .007, .005]))
            xx = np.logspace(-4, 0, 400); g = np.concatenate([[0], np.cumsum(0.5 * np.diff(xx) * ((xx ** 2 * (1 + (xx / .1) ** 2) ** -1.2)[1:] + (xx ** 2 * (1 + (xx / .1) ** 2) ** -1.2)[:-1]))]); g /= g[-1]
            for j in range(s.ns + 1):
                c = s.pure["tab"][j]
                if s.R2[j] <= 0: tab[j] = QB * c; continue
                x = s.rg / s.R2[j]; Mt = QB * np.interp(s.R2[j], s.rg, c); mg = min(10 ** lf[j] * s.M2[j], 0.5 * Mt); h = lambda q: (q / (q + 0.01)) ** 2
                ins = mg * h(x) / h(1.0) + (Mt - mg) * np.interp(x, xx, g, left=0.); tab[j] = np.where(x < 1, ins, QB * c)
            s.Mb = np.ascontiguousarray(tab)
        else: s.Mb = np.ascontiguousarray(QB * s.pure["tab"])
        s.ref = s.run(table=True); s.R2, s.M2 = s.track(s.ref["tab"], s.Mb)
        s.iout = [int(np.argmin(abs(s.t - t))) for t in s.to1]
        s.MbO = np.array([np.mean(s.Mb[(s.t >= a * (1 - 1e-9)) & (s.t <= b * (1 + 1e-9))], 0) for a, b in zip(s.to0, s.to1)])
        s.rads = []
        for o, z in enumerate(ZOUT):
            tot = s.ref["M"][o] + s.MbO[o]; s.rads.append(RADII + [s.so(tot, z, d)[0] for d in (2500., 500., 200.)])
        s.Mlump = [s.so(s.ref["M"][o] + s.MbO[o], z, 200.)[1] for o, z in enumerate(ZOUT)]; return s
    def cum(s, M, r): return np.interp(np.log(r), np.log(s.rg), M)
    def keep(s, run):
        return np.array([[s.cum(run["M"][o], r) / max(s.cum(s.ref["M"][o], r), 1e-30) if r > 0 else np.nan for r in s.rads[o]] for o in range(len(ZOUT))])
# ---------------------------------------------------------------- kicks
def vout(vk, m, z, rule, where, mu, vlump=None):
    v = v200(m, z) if vlump is None else vlump
    if rule == "H": return np.full(len(m), float(vk))
    if rule == "S": q = vk ** 2 - (2.69 * v) ** 2
    elif where == "edge": q = vk ** 2 + 2 * vk * v * mu - v * v
    else: q = vk ** 2 + 2 * vk * 1.05 * v * mu + (1.05 ** 2 - 2.6 ** 2) * v * v
    return np.sqrt(np.clip(q, 0, None))
def kick_K1(L, vk, Mmin, rule="E", seed=0, thr=DC):
    """first entry into a small lump above Mmin from the walk's highest point below S(Mmin); returns run() arguments."""
    rng = np.random.default_rng([77, L.rng_seed, seed]); N = L.N; u = rng.random((6, N)); mu = 2 * u[3] - 1; cph = np.cos(2 * math.pi * u[4])
    tk = np.full(N, 1e30); vs = np.zeros(N); mode = np.zeros(N, np.int32)
    if rule != "N":
        T = np.clip(Sv(Mmin) - Sv(L.Mt), 0, None); tau = T * np.sin(0.5 * math.pi * u[0]) ** 2; top = L.d0 + np.sqrt(tau) * np.sqrt(-2 * np.log(u[1]))
        a = a_of_D(thr * D0 / np.maximum(top, 1e-9)); ok = (T > 0) & (a <= 1.0); m = np.maximum(M_of_S(Sv(L.Mt) + tau), Mmin); zz = 1 / np.where(ok, a, 1.) - 1
        t = t_of_a(np.where(ok, a, 1.)); Mm = np.interp(t, L.t, L.M2); small = ok & (m < 0.5 * Mm) | ok & (Mm < Mmin) & (m < L.M0)
        tk[small] = t[small]; vs = vout(vk, m, zz, rule, "edge", 2 * u[2] - 1); mode[small] = 2
    return dict(vk=vk, Mmin=Mmin, kick1=1, tk=tk, vsub=vs, mode=mode, mu=mu, cph=cph)
def kick_time(L, vk, tk, rule="E", seed=0):
    """K2/K3: kick at time tk (array); outside the main lump the bit sits in a lump m drawn from the walk's first crossing."""
    rng = np.random.default_rng([88, L.rng_seed, seed]); N = L.N; u = rng.random((6, N)); g = rng.normal(size=N); t = np.minimum(tk, L.t[-1]); a = a_of_t(t)
    b = np.clip(DC * D0 / D(a) - L.d0, 0, None); S = Sv(L.Mt) + b * b / np.maximum(g * g, 1e-12); m = np.where(S < _sg[0] ** 2, M_of_S(S), 1e5)
    m = np.minimum(m, np.maximum(np.interp(t, L.t, L.M2), 1e5))
    return dict(vk=vk, tk=np.where(tk <= L.t[-1], tk, 1e30), vsub=vout(vk, m, 1 / a - 1, rule, "in", 2 * u[2] - 1), mode=np.full(N, 3, np.int32), mu=2 * u[3] - 1, cph=np.cos(2 * math.pi * u[4]))
def kick_K2(L, vk, zk, rule="E", seed=0): return kick_time(L, vk, np.full(L.N, float(t_of_a(1 / (1 + zk)))), rule, seed)
def kick_K3(L, vk, tau, rule="E", seed=0):
    return kick_time(L, vk, -tau / GYR * np.log(np.random.default_rng([99, L.rng_seed, seed]).random(L.N)), rule, seed)

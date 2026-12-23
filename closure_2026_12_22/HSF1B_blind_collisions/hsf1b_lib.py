"""HSF1B: set-up of the runs around hsf1b.c. Units kpc, km/s, Msun, time kpc/(km/s) = TU Gyr."""
import ctypes as C, math, os, sys, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); EXT = os.path.join(REPO, "_external_data", "hsf1b"); os.makedirs(EXT, exist_ok=True)
sys.path.insert(0, os.path.join(HERE, "..", "CLF3_soft_where_held")); import clf3_term as T3
KPC = 3.0856776e19; G = 6.6743e-11 * 1.98892e30 / KPC / 1e6; A0 = {f: a * KPC / 1e6 for f, a in dict(canonical=9.3603e-11, alt=1.1312e-10).items()}; TU = KPC / 1e3 / 3.15576e16
h = 0.674; H0 = h * 0.1; OB = 0.0224 / h ** 2; RAT = 5.41; OM = (1 + RAT) * OB; OL = 1 - OM; RHO0 = 3 * H0 ** 2 * OM / (8 * math.pi * G)
t_of_z = lambda z: 2 / (3 * H0 * math.sqrt(OL)) * np.arcsinh(math.sqrt(OL / OM) * (1 + np.asarray(z, float)) ** -1.5); z_of_t = lambda t: (np.sinh(1.5 * H0 * math.sqrt(OL) * np.asarray(t)) * math.sqrt(OM / OL)) ** (-2 / 3) - 1; T0 = float(t_of_z(0)); Hz = lambda z: H0 * math.sqrt(OM * (1 + z) ** 3 + OL)
class Par(C.Structure): _fields_ = [(k, C.c_double) for k in "G a0 Mb ah lam ratio X rmin sep cdt dtmax tab0 dtab push box Om H0 rb0 xR".split()] + [(k, C.c_int) for k in "n nmob nreg ntab ng pad".split()]
def build():
    so = os.path.join(EXT, "core.so"); src = os.path.join(HERE, "hsf1b.c")
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src): os.system(f"cc -O3 -ffast-math -fno-finite-math-only -shared -fPIC -o {so}.{os.getpid()} {src} -framework Accelerate"); os.replace(f"{so}.{os.getpid()}", so)
    return C.CDLL(so)
L_ = build(); D = np.ctypeslib.ndpointer(float, flags="C"); I = C.c_int; F = C.c_double
L_.init.argtypes = [F, F]; L_.u1of.argtypes = [F]; L_.u1of.restype = F; L_.advance.argtypes = [C.POINTER(Par), F, F] + [D] * 12; L_.advance.restype = C.c_long; L_.field.argtypes = [I, D, D, F, F, D, D]; L_.potential.argtypes = [I, I, D, D, D, D, F, F]; L_.nodes.argtypes = [D]; L_.solve.argtypes = [I, F, I, D, D, D, F, F, D, D]; L_.potential.restype = F
law = lambda n: n / 2 + np.sqrt(n * n / 4 + n); MS = (1e9, 1e10, 1e11); RH = {1e9: 2.0, 1e10: 4.0, 1e11: 8.0}; ah = lambda M, k=1.0: k * RH[M] / (1 + math.sqrt(2))
def edge(M, foot, mu, theta=0.8):
    f = os.path.join(EXT, f"family_{theta:g}.npz")
    if os.path.exists(f): Z = np.load(f); fam = tuple(Z[f"a{i}"] for i in range(len(Z.files)))
    else: fam = T3.family(theta); np.savez(f, **{f"a{i}": q for i, q in enumerate(fam)})
    o = T3.halo(G * M * (mu / 1e3) ** 2 / A0[foot], theta, fam); return o[0] / mu * 1e3, M / o[1]
class Run:
    def __init__(s, foot, M, R, m, mu, w, theta=0.8, eps=0.003, nmob=None, nreg=0, ng=640, X=1.0, spread=0, ratio=1e30, lam=0.0, cdt=0.2, push=1.0, box=0.0, dtmax=2.0, v=None, tab=(0.0, 1.05), a=None):
        """mu in per Mpc and w: functions of time"""
        n = len(R); s.th, s.eps = theta, eps; nt = 6000; s.t0, s.t1 = tab[0], tab[1] * T0; tt = np.linspace(s.t0, s.t1, nt); s.Tmu = np.array([mu(q) for q in tt], float) / 1e3; s.Tw = np.array([w(q) for q in tt], float)
        s.p = Par(G=G, a0=A0[foot], Mb=M, ah=a if a else ah(M), lam=lam, ratio=ratio, X=X, rmin=0.02, sep=1e-4, cdt=cdt, dtmax=dtmax / TU / 1e3, tab0=s.t0, dtab=tt[1] - tt[0], push=push, box=box, Om=OM, H0=H0, rb0=RHO0 / (1 + RAT), xR=(3 * X * M / (4 * math.pi * RHO0 / (1 + RAT))) ** (1 / 3), pad=spread, n=n, nmob=nmob or n, nreg=nreg, ntab=nt, ng=ng)
        s.R = np.array(R, float); s.m = np.array(m, float); s.q = np.cumsum(s.m); s.v = np.zeros(n) if v is None else np.array(v, float); s.x = np.zeros(ng); s.u = np.zeros(n); s.lost = np.zeros(n); s.vin = np.zeros(n); s.first = np.array([-1.0]); s.info = np.zeros(4); s.steps = s.nit = s.bad = 0
        s.b = 0.5 * (s.m + np.append(s.m[1:], 0)); s.x[:] = 1e-9
    def go(s, ta, tb):
        L_.init(s.th, s.eps); k = L_.advance(C.byref(s.p), ta, tb, s.R, s.v, s.m, s.q, s.Tmu, s.Tw, s.x, s.u, s.lost, s.vin, s.first, s.info)
        if k < 0: raise RuntimeError(f"stopped ({k})")
        s.steps += k; s.nit += s.info[0]; s.bad += int(s.info[1]); return k
    def mb(s, t):
        """ordinary matter inside each border"""
        w = float(np.interp(t, np.linspace(s.t0, s.t1, len(s.Tw)), s.Tw)); f = s.R / (s.R + s.p.ah)
        if s.p.pad: c = s.R * (1 + float(z_of_t(t))); return 4 * math.pi / 3 * s.p.rb0 * c ** 3 - w * s.p.Mb * np.minimum(1, c / s.p.xR) ** 3 + w * s.p.Mb * f * f
        c = np.cumsum(s.m) / s.p.ratio; r = np.where(np.arange(len(c)) < s.p.nreg, c, c[s.p.nreg - 1] if s.p.nreg else 0); return (c - w / s.p.X * r if s.p.ratio < 1e29 else 0) + w * s.p.Mb * f * f
    def energy(s, t, mu):
        L_.init(s.th, s.eps); k = s.p.nmob; b = s.b[:k]; return float(0.5 * np.sum(b * s.v[:k] ** 2)), float(-np.sum(G * s.q[:k] * b / s.R[:k])), float(-np.sum(b * G * s.p.Mb / (s.R[:k] + s.p.ah))), float(-A0_(s) ** 2 / G * L_.potential(s.p.ng, len(s.R), s.x, s.R, s.m, s.q, mu / 1e3, G / A0_(s)))
A0_ = lambda s: s.p.a0
def ball(Mtot, tc, zi):
    """1 + delta of a ball in the Hubble flow at zi whose edge turns round at tc under gravity alone"""
    ti = float(t_of_z(zi)); H = Hz(zi); rho = RHO0 * (1 + zi) ** 3
    def turn(d):
        r = (Mtot / (4 * math.pi / 3 * rho * (1 + d))) ** (1 / 3); v = H * r; t = ti; ac = lambda r: -G * Mtot / r ** 2 + H0 ** 2 * OL * r
        while t < 1.5 * tc:
            dt = 0.002 * t; k = v + 0.5 * dt * ac(r); r += dt * k; vn = k + 0.5 * dt * ac(r)
            if vn <= 0: return t + dt * v / (v - vn)
            v = vn; t += dt
        return 9e9
    lo, hi = 1e-3, 30.0
    for _ in range(50): m = math.sqrt(lo * hi); lo, hi = (m, hi) if turn(m) > tc else (lo, m)
    return 1 + math.sqrt(lo * hi)
MUS = {"4": lambda t: 4.0, "6.3": lambda t: 6.3, "10": lambda t: 10.0, "STEP": lambda t: 6.3 + 993.7 * 0.5 * (1 + math.tanh((float(z_of_t(t)) - 2) / 0.5)), "POWER": lambda t: 6.3 * (1 + float(z_of_t(t))) ** 4}; TODAY = {"4": 4.0, "6.3": 6.3, "10": 10.0, "STEP": 6.3 + 993.7 * 0.5 * (1 + math.tanh(-4)), "POWER": 6.3}
HIST = [(tc, dt, d, X) for tc in (1.5, 6.0) for dt in (0.3, 2.5) for d, X in (("flat", 1.0), ("dense", 1.0), ("dense", 3.0))]
def cut(Q, n, fine):
    """Q in n shells: equal, or growing outwards with the last fine times the first"""
    w = fine ** (np.arange(n) / (n - 1)); return Q * w / w.sum()
def history(foot, M, mu, hist, n1=240, n2=100, zi=20.0, big=10.0, fine=1.0, **kw):
    tc, dt, d, X = hist; ti = float(t_of_z(zi)); tc, dt = tc / TU, dt / TU; Mt = (1 + RAT) * X * M; de = ball(Mt, tc, zi) if d == "dense" else 1.0; rho = RHO0 * (1 + zi) ** 3; m1 = cut(RAT * X * M, n1, fine); g = 1.0; tot = (big - 1) * RAT * X * M
    lo, hi = 1.0, 1.5
    for _ in range(80): g = 0.5 * (lo + hi); lo, hi = (g, hi) if m1[-1] * g * (g ** n2 - 1) / max(g - 1, 1e-12) < tot else (lo, g)
    m = np.concatenate([m1, m1[-1] * g ** np.arange(1, n2 + 1)]); q = np.cumsum(m) * (1 + RAT) / RAT; vol = np.where(q <= Mt * (1 + 1e-9), q / de, Mt / de + (q - Mt)) / rho; R = (vol * 3 / (4 * math.pi)) ** (1 / 3)
    w = lambda t: 0.0 if t < tc - dt / 2 else 1.0 if t > tc + dt / 2 else 0.5 * (1 - math.cos(math.pi * (t - tc + dt / 2) / dt)); return Run(foot, M, R, m, MUS[mu], w, nreg=n1, X=X, ratio=RAT, lam=H0 ** 2 * OL, v=Hz(zi) * R, tab=(0.9 * ti, 1.01), **kw), ti
def sample(s, rr, t):
    """at fixed radii: u/u1, |v| over circular, push over pull, pull (km/s)^2/kpc, charge inside"""
    lr = np.log(s.R); f = lambda y: np.interp(np.log(rr), lr, y); mu = float(np.interp(t, np.linspace(s.t0, s.t1, len(s.Tmu)), s.Tmu)); gf = 0.2 * np.exp(np.arange(s.p.ng) * math.log(s.R[-1] / 0.2) / (s.p.ng - 1)); c = 0.5 * (gf + np.append(0, gf[:-1])); u1 = np.array([L_.u1of(q) for q in mu * np.abs(np.interp(np.log(rr), np.log(c), s.x))]); g = G * (f(s.q) + f(s.mb(t))) / rr ** 2; return np.array([f(s.u) / np.maximum(u1, 1e-30), np.abs(f(s.v)) / np.sqrt(g * rr), s.p.a0 * f(s.u) / g, g, np.interp(rr ** 3, s.R ** 3, s.q)])

"""CLF6: set-up, one formation run and its score. The inner loop is clf6_core.c (built by build.sh). Units kpc, km/s, Msun; time kpc/(km/s). Rules FROZEN_CRITERIA.md sections 4 to 6; readings DEPARTURES.md."""
import sys, os, math, ctypes as C, json, time; sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); EXT = os.path.join(REPO, "_external_data", "clf6"); sys.path.insert(0, os.path.join(REPO, "closure_2026_12_22", "CLF3_soft_where_held"))
import clf3_term as T3
KPC = 3.0856776e19; G = 6.6743e-11 * 1.98892e30 / KPC / 1e6; A0 = {f: a * KPC / 1e6 for f, a in dict(canonical=9.3603e-11, alt=1.1312e-10).items()}; TU = KPC / 1e3 / 3.15576e16   # TU: Gyr per time unit
H0 = 0.065; OM = (0.0215 + 0.11958) / 0.65 ** 2; OL = 1 - OM
t_of_z = lambda z: 2 / (3 * H0 * math.sqrt(OL)) * np.arcsinh(math.sqrt(OL / OM) * (1 + np.asarray(z, float)) ** -1.5)
a_of_t = lambda t: (np.sinh(1.5 * H0 * math.sqrt(OL) * np.asarray(t, float)) * math.sqrt(OM / OL)) ** (2 / 3)
Hz = lambda z: H0 * math.sqrt(OM * (1 + z) ** 3 + OL); RHO0 = OM * 3 * H0 ** 2 / (8 * math.pi * G); T0 = float(t_of_z(0))
law = lambda n: n / 2 + np.sqrt(n * n / 4 + n)
class Par(C.Structure): _fields_ = [(k, C.c_double) for k in "x0 dx a0 G uc sign lam dt0 etat tau Re lt0 dlt".split()] + [(k, C.c_int) for k in "n mode body ntab setj pad".split()]
_so = C.CDLL(os.path.join(EXT, "clf6_core.so")); _d = np.ctypeslib.ndpointer(float, flags="C"); _i = np.ctypeslib.ndpointer(np.int32, flags="C"); PP = C.POINTER(Par); D = C.c_double
_so.set_theta.argtypes = [D]; _so.u1_public.argtypes = [D]; _so.u1_public.restype = D
_so.field.argtypes = [C.c_int, D, D, _d, D, C.c_int, D, D, D, _d, _d]; _so.field.restype = C.c_int
_so.deposit.argtypes = [PP, C.c_int, _d, _d, _d]
_so.advance.argtypes = [PP, C.c_int] + [_d] * 5 + [_i, _d, _d, D, D] + [_d] * 7 + [_i]; _so.advance.restype = C.c_long
_so.energies.argtypes = [PP, C.c_int] + [_d] * 4 + [D] + [_d] * 5; _so.turn_time.argtypes = [PP, D, D, D, D, D, _d, _d, D]; _so.turn_time.restype = D
u1_of = _so.u1_public
def body(kind, x):
    x = np.asarray(x, float); return np.ones_like(x) if kind == 0 else 1 - np.exp(-x) * (1 + x + x * x / 2) if kind == 1 else 1 - np.exp(-x) * (1 + x)
class Sys:
    """shells, tables of time and the clock's field"""
    def __init__(s, foot, theta=0.8, mode=2, n=300, rin=0.1, rout=4000.0, uc=100.0, body=1, dt0=0.4, etat=0.003, sign=1, lam=False, setj=1, tau=0.0, Re=0.0):
        s.mode = mode; s.n = n; _so.set_theta(theta); s.p = Par(x0=math.log(rin), dx=math.log(rout / rin) / (n - 1), a0=A0[foot], G=G, uc=uc, sign=sign, lam=H0 ** 2 * OL if lam else 0.0, dt0=dt0 / TU / 1e3, etat=etat, tau=tau / TU, Re=Re, n=n, mode=mode, body=body, setj=setj)
        s.rf = np.exp(s.p.x0 + (np.arange(n) + 0.5) * s.p.dx); s.X = np.zeros(n); s.pull = np.zeros(n); s.uf = np.zeros(n); s.out = np.zeros(6); s.steps = 0; s.nit = 0
    def tables(s, ta, tb, mu, Mb, h, nt=4000):
        lt = np.linspace(math.log(ta * 0.999), math.log(tb * 1.001), nt); t = np.exp(lt); s.p.lt0 = lt[0]; s.p.dlt = lt[1] - lt[0]; s.p.ntab = nt; f = lambda q: np.ascontiguousarray(np.broadcast_to(np.asarray(q(t), float), t.shape)).copy(); s.Tmu, s.Tmb, s.Tsz = f(mu) / 1e3, f(Mb), f(h)   # mu per Mpc in, per kpc kept
    def shells(s, r, v, m, jf=None, j=None):
        s.r, s.v, s.m = (np.array(q, float) for q in (r, v, m)); N = len(s.r); s.N = N; s.j = np.zeros(N) if j is None else np.array(j, float); s.jf = np.zeros(N) if jf is None else np.array(jf, float); s.turn = np.zeros(N, np.int32); s.inn = np.zeros(N, np.int32); s.t1 = np.full(N, np.nan); s.t2 = np.full(N, np.nan)
    def go(s, ta, tb):
        k = _so.advance(C.byref(s.p), s.N, s.r, s.v, s.j, s.m, s.jf, s.turn, s.t1, s.t2, ta, tb, s.Tmu, s.Tmb, s.Tsz, s.X, s.pull, s.uf, s.out, s.inn)
        if k < 0: raise RuntimeError(f"field did not converge at t = {s.out[0]*TU:.3f} Gyr")
        s.steps += k; s.nit += s.out[3]
    def energy(s, t): E = np.zeros(4); _so.energies(C.byref(s.p), s.N, s.r, s.v, s.j, s.m, t, s.Tmu, s.Tmb, s.Tsz, s.X, E); return E
    def static_field(s, mk, mu):
        k = _so.field(s.n, s.p.x0, s.p.dx, np.ascontiguousarray(mk, float), mu / 1e3, s.mode, s.p.uc, s.p.a0, G, s.X, s.uf)
        if k < 0: raise RuntimeError("field did not converge")
        return k
    def q_at(s, r): q = s.r.argsort(); return np.interp(r, s.r[q], np.cumsum(s.m[q]) - 0.5 * s.m[q])
# ---------------------------------------------------------------- the edge of CLF3's halo
def edges(foot, theta, mu, masses):
    """edge in kpc and charge over ordinary matter of CLF3's halo round a point body; the family is kept outside git"""
    f = os.path.join(EXT, f"family_{theta:g}.npz")
    if os.path.exists(f): Z = np.load(f); fam = tuple(Z[f"a{i}"] for i in range(8))
    else: fam = T3.family(theta); np.savez(f, **{f"a{i}": q for i, q in enumerate(fam)})
    out = []
    for M in masses: h = T3.halo(G * M * (mu / 1e3) ** 2 / A0[foot], theta, fam); out.append((h[0] / mu * 1e3, 1 / h[1]))
    return out
R3 = lambda M: 52.7 * (M / 1e10) ** (1 / 3); hdisc = lambda M: 3.2 * (M / 1e10) ** 0.35
# ---------------------------------------------------------------- one formation run
JS = np.array([0.05, 0.1, 0.2, 0.3, 0.4])
def setup(M, foot, mu0, model="term", theta=0.8, shells=10000, jset=JS, qtot=59.5, grow=0.75, mbz=None, zi=30.0, power=1.5, k2=None, tend=1.0, **kw):
    """model: term (CLF3), one (one stiffness 2.6 (1+z)^2), none. k2: ln(second over first turnaround time) as a polynomial in ln(mass share); None: found by repeating the run without a clock"""
    if k2 is None: k2 = second_turn(M, tuple(jset), qtot, grow, mbz, zi)
    s = Sys(foot, theta=theta, mode=dict(none=0, one=1, term=2)[model], **kw); ti = float(t_of_z(zi)); z = lambda t: np.maximum(1 / a_of_t(t) - 1, 0)
    mu = (lambda t: 2.6 * (1 + z(t)) ** 2) if model == "one" else (lambda t: mu0 * (1 + z(t)) ** power); Mb = (lambda t: M * np.exp(-grow * z(t))) if mbz is None else (lambda t: M * np.exp(-grow * np.maximum(z(t) - mbz, 0)))
    s.tables(ti, T0 * tend, mu, Mb, lambda t: hdisc(M) * (1 + z(t)) ** -0.5)
    N = shells // len(jset) * len(jset); share = (np.arange(N) + 0.5) / N; q = qtot * M * share; m = np.full(N, qtot * M / N); rho = RHO0 * (1 + zi) ** 3; Hi = Hz(zi)
    lab = np.geomspace(0.3 / N, 1, 70); want = np.maximum(t_of_z(-np.log(lab) / grow) / np.exp(np.polyval(k2, np.log(np.maximum(lab, KF[0])))), 1.25 * ti); ld = np.empty(len(lab))
    for i, (f, tw) in enumerate(zip(lab, want)):
        Q = f * qtot * M; Mt = Q * (1 + 1 / qtot); lo, hi = math.log(1e-3), math.log(50.0)
        for _ in range(45): c = (lo + hi) / 2; r0 = (3 * Mt / (4 * math.pi * rho * (1 + math.exp(c)))) ** (1 / 3); tt = _so.turn_time(C.byref(s.p), Q, r0, Hi * r0, ti, 1.5 * T0, s.Tmb, s.Tsz, 1e-3); lo, hi = (lo, c) if tt < tw else (c, hi)
        ld[i] = c
    de = np.exp(np.interp(np.log(share), np.log(lab), ld)); r = np.maximum.accumulate((3 * q * (1 + 1 / qtot) / (4 * math.pi * rho * (1 + de))) ** (1 / 3))
    s.shells(r, Hi * r, m, np.tile(jset, N // len(jset))); s.ti = ti; s.delta = de; s.share = share; s.M = M; s.foot = foot; s.h = hdisc(M); s.qtot = qtot; s.grow = grow; return s
KF = np.array([0.004, 0.008, 0.016, 0.03, 0.05, 0.08, 0.12, 0.17, 0.23, 0.3, 0.38, 0.46, 0.55, 0.64, 0.73, 0.82, 0.91, 0.98]); _K2 = {}
def growth(s):
    """z at which the share f has turned round twice, by counting shells"""
    t = np.sort(np.where(np.isfinite(s.t2), s.t2, 1e30)); c = np.interp(KF, (np.arange(s.N) + 0.5) / s.N, t); return 1 / a_of_t(np.minimum(c, 1e3)) - 1, c
def second_turn(M, jset, qtot, grow, mbz, zi):
    """the frozen growth: repeat the run without a clock, correcting ln(t2/t1) until the share f has turned twice at z = -ln f/grow"""
    key = (M, jset, qtot, grow, mbz, zi); f = os.path.join(EXT, "k2.json"); D_ = json.load(open(f)) if os.path.exists(f) else {}; kk = repr(key)
    if kk in D_: return np.array(D_[kk])
    k2 = np.array([0.0, 0.0, math.log(2.6)]); K = KF < 0.85; want = t_of_z(-np.log(KF) / grow)
    for _ in range(5):
        s = setup(M, "canonical", 1.0, "none", shells=5000, jset=np.array(jset), qtot=qtot, grow=grow, mbz=mbz, zi=zi, k2=k2, tend=1.6); s.go(s.ti, 1.55 * T0); e = np.log(np.minimum(growth(s)[1], 1.55 * T0) / want)[K]; k2 = k2 + (0.7 * np.polyfit(np.log(KF[K]), e, 2) if _ < 4 else 0)
    miss = np.max(np.abs(e))
    if miss > 0.15: print(f'growth of {kk}: off by up to {miss:.2f} in ln t', flush=True)
    if miss > 0.3: raise RuntimeError('growth not reached')
    D_ = json.load(open(f)) if os.path.exists(f) else {}; D_[kk] = k2.tolist(); json.dump(D_, open(f + f".{os.getpid()}", "w")); os.replace(f + f".{os.getpid()}", f); return k2
def lawpull(s, r): return s.p.a0 * law(G * s.M * body(s.p.body, r / s.h) / r ** 2 / s.p.a0)
def run(s, rad, window=1.0, nsamp=100, snaps=()):
    """to today; pulls at the radii rad sampled over the last window Gyr. returns D, swing"""
    t = s.ti; ts = T0 - window / TU; S = []; keep = []
    for z in sorted(snaps, reverse=True): tz = min(float(t_of_z(z)), ts); s.go(t, tz); t = tz; keep.append((z, s.r.copy(), s.v.copy(), s.uf.copy(), s.pull.copy()))
    s.go(t, ts); g = np.linspace(ts, T0, nsamp + 1); P = lambda: np.interp(np.log(rad), np.log(s.rf[:-1]), np.log10(s.pull[:-1])); S.append(P()); full = [s.pull[:-1].copy()]
    for a, b in zip(g[:-1], g[1:]): s.go(a, b); S.append(P()); full.append(s.pull[:-1].copy())
    S = np.array(S); s.keep = keep; s.mean = np.mean(full, 0); return np.log10(np.mean(10 ** S, 0)) - np.log10(lawpull(s, rad)), S.max(0) - S.min(0)
def radii(M, edge): return np.geomspace(2 * hdisc(M), 0.9 * edge, 8)

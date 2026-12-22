"""PKW3 library, own program: the peaked-window law. U = -2 pi G Int ds Int d3x rho_s^2 [1 + e(u) w(c)], u = G rho_s sqrt(s)/a0, c = -s Lap rho_s/(3 rho_s), w = max(c,0)^m.
Extra pull a = 2 pi G Int ds Int d3z [F_r grad K_s + F_q grad Lap K_s](x - z), F_r = rho((2e + u e') w - c e w'), F_q = -(s/3) rho e w'.  e(u) from an own basis (not quick_look's splines). PKW3_MUTATE=1: e times 2/3. Information only; kappa = 1/2 and L* FITTED; footings never pooled."""
import os, sys, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np; np.seterr(all="ignore")
MUT = os.environ.get("PKW3_MUTATE") == "1"; HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, *[".."] * 3))
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; G = 6.6743e-11; MS = 1.98892e30; PC = 3.0856775814913673e16; KPC = 1e3 * PC; AU = 1.495978707e11
def law(y): y = np.asarray(y, float); return .5 * (y + np.sqrt(y * y + 4 * y))
def ang(p, q):
    """averages over directions of exp(-|p-q|^2/2) and of (|p-q|^2 - 3) exp(..) (= s Lap), and their derivatives in p"""
    pq = np.maximum(p * q, 1e-300); a, b = q - p, q + p; e1, e2 = np.exp(-a * a / 2), np.exp(-b * b / 2); A0 = (e1 - e2) / (2 * pq); A2 = ((a * a - 1) * e1 - (b * b - 1) * e2) / (2 * pq); d0 = (a * e1 + b * e2) / (2 * pq) - A0 / p; d2 = (a * (a * a - 3) * e1 + b * (b * b - 3) * e2) / (2 * pq) - A2 / p; sm = pq < 1e-4; E = np.exp(-(p * p + q * q) / 2); return np.where(sm, E, A0), np.where(sm, (p * p + q * q - 3) * E, A2), d0, d2
def wgt(c, m): cp = np.maximum(c, 0.); return (np.ones_like(c), np.zeros_like(c)) if m == 0 else (cp ** m, m * cp ** (m - 1))
class Law:
    UJ = 10. ** np.linspace(-14, 13, 55)
    def __init__(s, m):
        s.m = m; f = os.path.join(os.environ.get("PKW3_SCRATCH", "/nonexistent"), f"e_{m}.npy")
        if os.path.exists(f): s.c = np.load(f)
        else:
            s.c = s.solve()
            if os.path.isdir(os.path.dirname(f)): np.save(f, s.c)
        l = np.linspace(-16, 15, 31001); u = 10 ** l; r = 1 / (1 + u[:, None] / s.UJ); k = 2 / 3 if MUT else 1.; b = s.c / np.sqrt(s.UJ); s.l, s.E, s.D = l, k * r @ b, k * (-u[:, None] / s.UJ * r ** 2) @ b
    def eu(s, u): L = (np.log10(np.maximum(u, 1e-16)) + 16) * 1000; i = np.clip(L, 0, 30999).astype(int); f = np.clip(L - i, 0, 1); return s.E[i] * (1 - f) + s.E[i + 1] * f, s.D[i] * (1 - f) + s.D[i + 1] * f
    def resp(s, y, uj):
        """pull over Newton's of a lone point (y at the test point) if e = 1/(1 + u/uj)"""
        lt = np.linspace(math.log(1e-3), math.log(12), 260)[:, None]; p = np.exp(lt); t, w = np.polynomial.legendre.leggauss(160); q = 4 * (t + 1); w = 4 * w; r = (2 * np.pi) ** -1.5 * np.exp(-q * q / 2)[None]; u = y * p * p * r; f = 1 / (1 + u / uj); uf = -u / uj * f * f; c = 1 - q * q / 3; W, Wp = wgt(c, s.m); Fr = r * ((2 * f + uf) * W - c * f * Wp); Fq = -r * f * Wp / 3; _, _, d0, d2 = ang(p, q)
        I = 2 * np.pi * 4 * np.pi * (q * q * w * (2 * np.pi) ** -1.5 * (Fr * d0 + Fq * d2)).sum(1); return -np.trapz(I * 2 * p[:, 0] ** 2, lt[:, 0]) # ds = 2 s dln p, in units of G M/d^2
    def solve(s):
        ly = np.linspace(-9, 9, 181); g = np.linspace(-22, 23, 361); R = np.array([s.resp(10. ** v, 1.) for v in g]); lj = np.log10(s.UJ); A = np.stack([np.interp(ly - j, g, R) for j in lj], 1) / np.sqrt(s.UJ); nu = law(10 ** ly) / 10 ** ly; w = 1 / (nu - 1); return np.linalg.lstsq(np.vstack([A * w[:, None], 1e-4 * np.eye(len(lj))]), np.append((nu - 1) * w, np.zeros(len(lj))), rcond=None)[0]
    def F(s, rho, q, ss, ga):
        """rho (any mass unit), q = Lap rho_s, ss = s, ga = G/a0 in the same units"""
        r = np.maximum(rho, 1e-300); e, ue = s.eu(ga * r * math.sqrt(ss) if np.isscalar(ss) else ga * r * np.sqrt(ss)); c = -ss * q / (3 * r); w, wp = wgt(c, s.m); return r * ((2 * e + ue) * w - c * e * wp), -r * e * wp * ss / 3
class Sph:
    """round bodies: windows prepared once for all masses. rs: list of radii (body scale 1), prof: 'plummer' or 'point'"""
    def __init__(s, rs, lo=.01, hi=3e3, nR=190, prof="plummer"):
        s.r = np.asarray(rs, float); s.lR = np.linspace(math.log(lo), math.log(hi), nR); s.R = np.exp(s.lR); t, w = np.polynomial.legendre.leggauss(90); tk, wk = np.polynomial.legendre.leggauss(56); sh = np.geomspace(1e-3, 2e3, 420); msh = 3 * sh ** 3 * (1 + sh * sh) ** -2.5 * math.log(sh[1] / sh[0]); msh /= msh.sum(); s.t = []
        for R in s.R:
            a = np.maximum(s.r - 7 * R, 0)[:, None]; b = s.r[:, None] + 7 * R; z = a + (b - a) * (t + 1) / 2; wz = (b - a) / 2 * w; n = (2 * np.pi) ** -1.5 / R ** 3; Z = z / R
            if prof == "point": rho = n * np.exp(-Z * Z / 2); q = rho * (Z * Z - 3) / R ** 2
            elif R > .5: A0, A2, _, _ = ang(Z[..., None], sh / R); rho = n * (A0 * msh).sum(-1); q = n * (A2 * msh).sum(-1) / R ** 2
            else: x = np.maximum(z[..., None] + 7.5 * R * tk, 0); on = (z[..., None] + 7.5 * R * tk) > 0; lo_ = np.maximum(z - 7.5 * R, 0)[..., None]; hi_ = z[..., None] + 7.5 * R; x = lo_ + (hi_ - lo_) * (tk + 1) / 2; f = 3 * x * x * (1 + x * x) ** -2.5 * (hi_ - lo_) / 2 * wk; A0, A2, _, _ = ang(Z[..., None], x / R); rho = n * (A0 * f).sum(-1); q = n * (A2 * f).sum(-1) / R ** 2
            p = np.maximum(s.r[:, None] / R, 1e-30); pp = np.maximum(p, .02); _, _, d0, d2 = ang(pp, Z); k = 4 * np.pi * z * z * wz * n / R * p / pp; s.t.append((rho, q, k * d0, k * d2 / R ** 2))
    def pull(s, L_, y, cuts=(0.,), bg=0.):
        """extra inward pull in units of a0; y = G m/(a0 scale^2); bg: even medium, own masses per scale^3. [r, cut]"""
        I = np.stack([-2 * np.pi * y * 2 * R * R * ((lambda F: F[0] * a + F[1] * b)(L_.F(rho + bg, q, R * R, y))).sum(1) for R, (rho, q, a, b) in zip(s.R, s.t)], 1); h = s.lR[1] - s.lR[0]; T = np.concatenate([np.cumsum((.5 * (I[:, 1:] + I[:, :-1]) * h)[:, ::-1], 1)[:, ::-1], np.zeros((len(s.r), 1))], 1); return np.array([[T[i, 0] if c <= s.R[0] else np.interp(math.log(c), s.lR, T[i]) for c in cuts] for i in range(len(s.r))])
def mix(p, n=14, scale=1.):
    """(1 + r^2/scale^2)^-p as Gaussians: list of (amplitude at the centre, variance)"""
    l = np.linspace(-7 if p > 2 else -9, math.log(p) + 2.6, n); T = np.exp(l); A = T ** p * np.exp(-T); A /= math.gamma(p); return A * (l[1] - l[0]), scale ** 2 / 2 / T
def comps(M=1., X=(0, 0, 0.), v=0.): return [(M, tuple(map(float, X)), float(v))]                       # a Gaussian body of mass M, variance v
def plum(M=1., X=(0, 0, 0.), a=1.): A, V = mix(2.5, 16, a); m = A * (2 * np.pi * V) ** 1.5; m *= M / m.sum(); return [(float(mm), tuple(map(float, X)), float(vv)) for mm, vv in zip(m, V)]
def gauss(x, C, ss):
    """smoothed density and its Laplacian at x [n,3] of Gaussian bodies"""
    rho = np.zeros(len(x)); q = np.zeros_like(rho); old = None
    for M, X, v in C:
        if X != old: d2 = ((x - np.array(X)) ** 2).sum(-1); old = X
        V = ss + v; k = M * (2 * np.pi * V) ** -1.5 * np.exp(-d2 / 2 / V); rho += k; q += k * (d2 / V - 3) / V
    return rho, q
def cross(LL, tests, plus, minus, ga, rlo, rhi, cuts=(0.,), step=.42, dl=.13, ext=5.6, layer=None):
    """3-D sum. Extra pull, in a0, at tests from F(plus) - sum F(minus). plus, minus: (bodies, even medium, layer on). ga = G/a0 in the units used. Returns [law, cut, test, xyz]"""
    tests = np.asarray(tests, float); c0 = tests.mean(0); dm = np.linalg.norm(tests - c0, axis=1).max(); out = np.zeros((len(LL), len(cuts), len(tests), 3))
    for l in np.arange(math.log(rlo) + dl / 2, math.log(rhi), dl):
        R = math.exp(l); ss = R * R; n = int(math.ceil((ext * R + dm) / (step * R))); g = np.arange(-n, n + 1) * step * R; z = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1).reshape(-1, 3); z = z[(z ** 2).sum(1) < (ext * R + dm) ** 2] + c0; FF = [[0., 0.] for _ in LL]
        for (C, bg, lay), sg in [(plus, 1.)] + [(p, -1.) for p in minus]:
            r, q = gauss(z, C, ss); r = r + bg
            if lay: a, b = layer(z[:, 2], ss); r, q = r + a, q + b
            for i, L_ in enumerate(LL): f = L_.F(r, q, ss, ga); FF[i][0] = FF[i][0] + sg * f[0]; FF[i][1] = FF[i][1] + sg * f[1]
        for j, x in enumerate(tests):
            d = x - z; d2 = (d * d).sum(1); k = (2 * np.pi * ss) ** -1.5 * np.exp(-d2 / 2 / ss) * (step * R) ** 3 * 2 * np.pi * ga * 2 * ss * dl
            for i in range(len(LL)):
                a = ((k * (-FF[i][0] / ss + FF[i][1] / ss ** 2 * (5 - d2 / ss)))[:, None] * d).sum(0)
                for ic, c in enumerate(cuts): out[i, ic, j] += a * np.clip((l + dl / 2 - math.log(max(c, 1e-300))) / dl, 0, 1)
    return out
t_, w_ = np.polynomial.legendre.leggauss(6); DIR = np.array([[math.sqrt(1 - c * c), 0, c] for c in t_]); DW = w_ / 2        # axisymmetric about z
_g = (1 + 5 ** .5) / 2; ICO = np.array([[0, a, b * _g] for a in (-1, 1) for b in (-1, 1)] + [[a, b * _g, 0] for a in (-1, 1) for b in (-1, 1)] + [[a * _g, 0, b] for a in (-1, 1) for b in (-1, 1)]) / math.sqrt(1 + _g * _g)

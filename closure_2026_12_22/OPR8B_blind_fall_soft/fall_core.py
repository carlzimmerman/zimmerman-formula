"""OPR8B: the term of CLF3 derived again, its halos and far amplitude, and the push of two galaxies by finite elements.
Units: x = mu r, S = mu |Xi|/a0, u = |grad Xi|/a0, charge Q = G M_tau mu^2/a0. Energy density w(u, S) = u^2/2 - J(u) + eta(u, S); F = dw/du.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, math, numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.spatial import Delaunay
np.seterr(all="ignore")

# ---------------------------------------------------------------- the term
def J(u):
    """u^2/2 - u + ln(1 + u), by series when small"""
    u = np.asarray(u, float); s = sum((-1) ** (k + 1) * u ** k / k for k in range(3, 11)); return np.where(u < 0.02, s, u * u / 2 - u + np.log1p(u))
def Jp(u): return u * u / (1 + u)
def Jpp(u): return u * (2 + u) / (1 + u) ** 2
def L1(u):
    """u - ln(1 + u) = integral of v/(1 + v)"""
    u = np.asarray(u, float); s = sum((-1) ** k * u ** k / k for k in range(2, 11)); return np.where(u < 0.02, s, u - np.log1p(u))
def T0(a):
    """integral from 0 to a of min[v/(1+v), J'(a) - J'(v)]; the switch sits at X = a^2/(1+a)"""
    X = Jp(a); return L1(X) + Jp(a) * (a - X) - (J(a) - J(X))
_a = np.exp(np.linspace(np.log(1e-9), np.log(1e4), 6001)); _sp = CubicSpline(np.log(T0(_a)), np.log(_a))
def u1of(S, th): y = np.asarray(S, float) ** 2 / (2 * th); return np.where(y < 1e-24, np.cbrt(1.5 * y), np.exp(_sp(np.log(np.maximum(y, 1e-26)))))
def term(u, S, th, key=True):
    """w, F, w_S, w_uu, w_uS, w_SS. key False: constant stiffness, eta = S^2/2"""
    u = np.asarray(u, float); base = L1(u); F0 = u / (1 + u); Fu0 = 1 / (1 + u) ** 2
    if not key: return base + S * S / 2, F0, S * np.ones_like(u), Fu0, np.zeros_like(u * S), np.ones_like(u * S)
    a = u1of(S, th); X = Jp(a); lo, mid = u < X, (u >= X) & (u < a); g = (1 + a) / a; r = 1 - u / a
    eta_mid = th * (Jp(a) * (a - u) - (J(a) - J(u))); eta_lo = th * (L1(X) - L1(u) + Jp(a) * (a - X) - (J(a) - J(X)))
    w = base + np.where(lo, eta_lo, np.where(mid, eta_mid, 0.)); F = F0 - np.where(lo, th * F0, np.where(mid, th * (Jp(a) - Jp(u)), 0.))
    wS = np.where(lo, S, np.where(mid, S * (1 + a) * r, 0.)); wuu = np.where(lo, (1 - th) * Fu0, np.where(mid, Fu0 + th * Jpp(u), Fu0)); wuS = np.where(mid, -S * g, 0.)
    da = S * g / (th * Jpp(a)); wSS = np.where(lo, 1., np.where(mid, (1 + a) * r + S * da * (r + (1 + a) * u / a ** 2), 0.)); return w, F, wS, wuu, wuS, wSS
def pull_of(f, S, th, key=True):
    """u from the flux f"""
    u3 = f / (1 - f) if f < 1 else np.inf
    u3 = min(u3, 1e9)
    if not key: return u3
    a = float(u1of(S, th)); X = Jp(a); u = f / (1 - th - f) if f < 1 - th else np.inf
    if u <= X: return u
    c = f + th * Jp(a); q = math.sqrt((1 - c) ** 2 + 4 * th * c); u = 2 * c / (1 - c + q) if c < 1 else (q - 1 + c) / (2 * th); return u if u <= a else u3
law = lambda n: n / 2 + np.sqrt(n * n / 4 + n)                                             # u of the law from Newton's n = G M_b/(a0 r^2)

# ---------------------------------------------------------------- one galaxy: the outside, from far away inward, in ln x and ln S
X0 = 25.
def outer(lnA, th, key=True, xmin=1e-3, rtol=1e-9):
    S0 = math.exp(lnA - X0) / X0; u0 = S0 * (1 + 1 / X0); P0 = X0 ** 2 * float(term(u0, S0, th, key)[1])
    def rhs(t, y):
        x = math.exp(t); S = math.exp(min(y[0], 50)); P = math.exp(min(y[1], 50)); u = pull_of(P / x ** 2, S, th, key); a = float(u1of(S, th)) if key else 0.; e = S if not key or u < a * a / (1 + a) else S * (1 + a) * (1 - u / a) if u < a else 0.; return [-x * u / S, -x ** 3 * e / P]
    def edge(t, y): x = math.exp(t); S = math.exp(y[0]); f = math.exp(y[1]) / x ** 2; return math.log(max(f / (1 - f), 1e-300) / float(u1of(S, th))) if f < 1 else 1.
    edge.terminal = True; edge.direction = 1; full = lambda t, y: math.exp(y[1]) / math.exp(2 * t) - .995; full.terminal = True
    return solve_ivp(rhs, (math.log(X0), math.log(xmin)), [math.log(S0), math.log(P0)], events=[edge, full] if key else [full], rtol=rtol, atol=1e-11, method="DOP853", dense_output=True, max_step=.2)
class Family:
    """for every far amplitude A: charge Q, the point x_c where the stiffness sets in, S there"""
    def __init__(s, th, n=120, lo=1e-8, hi=60., store=None):
        s.th = th; la, Q, xc, Sc = [], [], [], []; fn = f"{store}/fam_{th:g}.npz" if store else None
        if fn and os.path.exists(fn): z = np.load(fn); s.lnA, s.lnQ, s.lnxc, s.lnSc = (z[k] for k in ("lnA", "lnQ", "lnxc", "lnSc"))
        else:
            for l in np.linspace(math.log(lo), math.log(hi), n):
                o = outer(l, th)
                if len(o.t_events[0]): t, y = o.t_events[0][0], o.y_events[0][0]; la.append(l); Q.append(y[1]); xc.append(t); Sc.append(y[0])
            s.lnA, s.lnQ, s.lnxc, s.lnSc = map(np.array, (la, Q, xc, Sc))
            if fn: np.savez(fn, lnA=s.lnA, lnQ=s.lnQ, lnxc=s.lnxc, lnSc=s.lnSc)
        s.A_ = CubicSpline(s.lnQ, s.lnA); s.x_ = CubicSpline(s.lnQ, s.lnxc); s.S_ = CubicSpline(s.lnQ, s.lnSc)
    def amp(s, Q): l = np.log(np.maximum(Q, 1e-12)); lc = np.clip(l, s.lnQ[0], s.lnQ[-1]); return np.exp(s.A_(lc) - lc)
    def xc(s, Q): return np.exp(s.x_(np.log(Q)))
    def field(s, Q, x):
        """u and S outside the charge Q at x (array), from the member with that charge (its own fresh integration)"""
        o = outer(float(s.A_(math.log(Q))), s.th); tc, yc = o.t_events[0][0], o.y_events[0][0]; x = np.asarray(x, float); u, S = np.zeros_like(x), np.zeros_like(x); xc = math.exp(tc); Sc = math.exp(yc[0]); k = math.sqrt(Q); prim = lambda y: .5 * k * np.log((y - k) / (y + k))   # integral of f/(1-f), f = Q/x^2
        out = x >= xc; f = Q / x[~out] ** 2; u[~out] = f / (1 - f); S[~out] = Sc + prim(xc) - prim(x[~out])
        far = x > X0; m = out & ~far; y = o.sol(np.log(x[m])); S[m] = np.exp(y[0]); u[m] = [pull_of(math.exp(p) / q ** 2, r, s.th) for p, q, r in zip(y[1], x[m], S[m])]; A = math.exp(float(s.A_(math.log(Q)))); S[far] = A * np.exp(-x[far]) / x[far]; u[far] = S[far] * (1 + 1 / x[far]); return u, S
    def halo(s, m, inside=True):
        """largest halo of a round point body of m = G M_b mu^2/a0: (R, Q). On the law the charge inside R is m/u(R), so R^2 = Q (Q + m)/m. It must end before x_c, and the law must hold (u >= u1(S)) all the way in"""
        def good(lq):
            Q = math.exp(lq); R = math.sqrt(Q * (Q + m) / m); xc = float(s.xc(Q))
            if R > xc * (1 + 1e-9): return False
            if not inside: return True
            k = math.sqrt(Q); prim = lambda y: .5 * k * math.log((y - k) / (y + k)); SR = math.exp(float(s.S_(lq))) + prim(xc) - prim(R); r = np.exp(np.linspace(math.log(1e-3 * R), math.log(R), 500)); g = law(m / r ** 2); d = np.r_[np.cumsum((.5 * (g[1:] + g[:-1]) * np.diff(r))[::-1])[::-1], 0]; return bool(np.all(g >= u1of(SR + d, s.th) * (1 - 1e-3)))
        lo, hi = s.lnQ[0], s.lnQ[-1]
        if not good(lo): return 0., 0.
        for _ in range(45): c = (lo + hi) / 2; lo, hi = (c, hi) if good(c) else (lo, c)
        Q = math.exp(lo); return math.sqrt(Q * (Q + m) / m), Q

# ---------------------------------------------------------------- two equal galaxies: finite elements before the mid-plane
def mesh(D, rmin, al, L0=15.):
    """triangles on [0, L] x [D/2 - L, D/2]; the galaxy sits at the origin. Squares are halved until smaller than al * distance"""
    L = D
    while L < L0: L *= 2
    n = [(np.array([0.]), np.array([D / 2 - L]))]; h = L; P = []; x, z = n[0]
    while len(x):
        dx = np.maximum(x - 0, 0); dz = np.where((z <= 0) & (z + h >= 0), 0, np.minimum(np.abs(z), np.abs(z + h))); r = np.hypot(dx, dz); big = h > al * np.maximum(r + .5 * h, rmin); k = ~big
        for a, b in ((0, 0), (h, 0), (0, h), (h, h), (h / 2, h / 2)): P.append(np.c_[x[k] + a, z[k] + b])
        x, z = x[big], z[big]; h /= 2; x, z = np.concatenate([x, x + h, x, x + h]), np.concatenate([z, z, z + h, z + h])
    P = np.concatenate(P); q = h / 8; key = np.unique(np.round((P - [0, D / 2]) / q).astype(np.int64), axis=0); P = key * q + [0, D / 2]; P[:, 1] = np.where(np.abs(P[:, 1]) < q / 4, 0, P[:, 1]); T = Delaunay(P).simplices; a, b, c = P[T[:, 0]], P[T[:, 1]], P[T[:, 2]]; ar = .5 * ((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (c[:, 0] - a[:, 0]) * (b[:, 1] - a[:, 1])); T[ar < 0] = T[ar < 0][:, ::-1]; ok = np.abs(ar) > 1e-9 * L * q; return P, T[ok], L
G7 = np.array([[1 / 3] * 3] + [[1 - 2 * a if i == j else a for j in range(3)] for a in (.470142064105115, .101286507323456) for i in range(3)]); W7 = np.array([.225] + [.132394152788506] * 3 + [.125939180544827] * 3); G3 = np.array([[.5, .5, 0], [0, .5, .5], [.5, 0, .5]])
class Pair:
    """the least energy of two equal galaxies at distance D, each with the charge profile Qenc(r) inside Re"""
    def __init__(s, D, Qenc, Re, th, key=True, al=.07, guess=None, PT=None):
        s.D, s.th, s.key, s.Re = D, th, key, Re; s.P, s.T, s.L = mesh(D, .15 * Re, al) if PT is None else PT; P, T = s.P, s.T; a, b, c = P[T[:, 0]], P[T[:, 1]], P[T[:, 2]]; s.ar = .5 * ((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (c[:, 0] - a[:, 0]) * (b[:, 1] - a[:, 1]))
        s.B = np.stack([b[:, 1] - c[:, 1], c[:, 1] - a[:, 1], a[:, 1] - b[:, 1]], 1) / (2 * s.ar[:, None]); s.C = np.stack([c[:, 0] - b[:, 0], a[:, 0] - c[:, 0], b[:, 0] - a[:, 0]], 1) / (2 * s.ar[:, None])
        # load: weak form of div(P), P = Qenc/r^2 along r, smooth and bounded; the part through the mid-plane is taken off
        x7 = np.einsum("qi,tik->tqk", G7, P[T]); r = np.maximum(np.hypot(x7[..., 0], x7[..., 1]), 1e-12); p = Qenc(np.minimum(r, Re)) / r ** 2; w = .5 * s.ar[:, None] * W7 * x7[..., 0]; vx, vz = (w * p * x7[..., 0] / r).sum(1), (w * p * x7[..., 1] / r).sum(1); f = np.zeros(len(P)); np.add.at(f, T, -(vx[:, None] * s.B + vz[:, None] * s.C))
        s.top = np.flatnonzero(np.abs(P[:, 1] - P[:, 1].max()) < 1e-9 * s.L); s.top = s.top[np.argsort(P[s.top, 0])]; zm = P[:, 1].max(); g, wg = np.polynomial.legendre.leggauss(6); x0, x1 = P[s.top[:-1], 0], P[s.top[1:], 0]
        for gi, wi in zip(g, wg): t = .5 * (1 + gi); x = x0 + t * (x1 - x0); rr = np.hypot(x, zm); q = .5 * x * Qenc(np.minimum(rr, Re)) / rr ** 2 * zm / rr * .5 * wi * (x1 - x0); np.add.at(f, s.top[:-1], q * (1 - t)); np.add.at(f, s.top[1:], q * t)
        s.fix = (np.abs(P[:, 0] - s.L) < 1e-9 * s.L) | (np.abs(P[:, 1] - P[:, 1].min()) < 1e-9 * s.L); f[s.fix] = 0; s.f = f; s.rq = (G3 @ np.eye(3))[None] * 0; s.r3 = np.einsum("qi,ti->tq", G3, P[T][..., 0]); s.wq = .5 * s.ar[:, None] / 3 * s.r3; s.free = np.flatnonzero(~s.fix); s.S = guess(np.hypot(P[:, 0], P[:, 1])) + guess(np.hypot(P[:, 0], P[:, 1] - D)); s.S[s.fix] = 0; s.solve()
    def local(s, S): St = S[s.T]; gx, gz = (St * s.B).sum(1), (St * s.C).sum(1); return gx, gz, np.maximum(np.hypot(gx, gz), 1e-14), np.maximum(St @ G3.T, 1e-20)
    def E(s, S): _, _, u, Sq = s.local(S); return float((s.wq * term(u[:, None], Sq, s.th, s.key)[0]).sum() - s.f @ S)
    def solve(s, tol=1e-9, nmax=60):
        S = s.S; E = s.E(S); T = s.T; I = np.repeat(T, 3, 1).ravel(); Jx = np.tile(T, (1, 3)).ravel()
        for s.it in range(nmax):
            gx, gz, u, Sq = s.local(S); w, F, wS, wuu, wuS, wSS = term(u[:, None], Sq, s.th, s.key); wuS = wuS * np.ones_like(Sq); wSS = wSS * np.ones_like(Sq); d = (gx[:, None] * s.B + gz[:, None] * s.C) / u[:, None]; W = s.wq; Fb = (W * F).sum(1); g = np.zeros(len(S)); np.add.at(g, T, Fb[:, None] * d + (W * wS) @ G3); g -= s.f
            c0, c1 = Fb / u, (W * wuu).sum(1) - Fb / u; K = c0[:, None, None] * (s.B[:, :, None] * s.B[:, None] + s.C[:, :, None] * s.C[:, None]) + c1[:, None, None] * d[:, :, None] * d[:, None]; m = (W * wuS) @ G3; K += d[:, :, None] * m[:, None] + m[:, :, None] * d[:, None] + np.einsum("tq,qi,qj->tij", W * wSS, G3, G3); A = sp.csc_matrix((K.ravel(), (I, Jx)), shape=(len(S),) * 2)[s.free][:, s.free]; st = np.zeros(len(S)); st[s.free] = splu(A, permc_spec="MMD_AT_PLUS_A", options=dict(SymmetricMode=True, DiagPivotThresh=.01)).solve(-g[s.free]); sl = float(g @ st); t = 1.
            while t > 1e-5:
                N = np.where(s.fix, 0, np.maximum(S + t * st, .1 * S)); En = s.E(N)
                if En <= E + 1e-4 * t * sl + 1e-13 * abs(E): break
                t *= .5
            if os.environ.get("FEM_LOG"): print("   ", s.it, E, sl, t, flush=True)
            S, E = N, En
            if abs(sl) < tol * abs(E): break
        s.S, s.Emin, s.res = S, E, abs(sl) / abs(E)
    def f_mid(s):
        """pressure on the mid-plane, (1/4 pi) times the integral of w over it"""
        x, S = s.P[s.top, 0], s.S[s.top]; dx, dS = np.diff(x), np.diff(S); u = np.maximum(np.abs(dS / dx), 1e-14); o = 0.
        for gi, wi in zip(*np.polynomial.legendre.leggauss(4)): t = .5 * (1 + gi); o += float((.25 * wi * dx * (x[:-1] + t * dx) * term(u, np.maximum(S[:-1] + t * dS, 1e-20), s.th, s.key)[0]).sum())
        return o
    def f_shell(s, ra, rb):
        """flux of momentum through the shell ra < r < rb round the galaxy"""
        gx, gz, u, Sq = s.local(s.S); r = np.hypot(s.P[:, 0], s.P[:, 1]); ch = np.clip((rb - r) / (rb - ra), 0, 1)[s.T]; cx, cz = (ch * s.B).sum(1), (ch * s.C).sum(1); w, F = term(u[:, None], Sq, s.th, s.key)[:2]; return float(-((s.wq * w).sum(1) * cz - (s.wq * F).sum(1) / u * gz * (gx * cx + gz * cz)).sum())

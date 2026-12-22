"""CLF4: the weak-field equations of FROZEN_CRITERIA.md section 3 for a round galaxy under a weak even outside push, first order, l = 1. Units: length r_M = sqrt(G M_b/a0), pull a0, G M_b = 1, time sqrt(r_M/a0).
Background: u = |grad Xi|. Inside R the clock stands: r^2 u^2/(1+u) = m_b + mu^2 Int r^2 S, S = -Xi, S' = -u; held charge m_t = r^2 u - m_b. Outside no charge: Q = r^2 u/(1+u), Q' = -mu^2 r^2 S. S and u continuous at R.
First order, in the frame of the rigid stars: charge displaced by grad(zeta cos), rho1 = -div(rho_t grad zeta), skin at R included.  (r^2 cr X')' - 2 ct X - mu^2 r^2 X = r^2 rho1, cr = 1/(1+u)^2, ct = 1/(1+u);  (r^2 f')' - 2 f = r^2 rho1;  phi' = f + alpha r, alpha = a - g from no net force on the stars;  zeta_tt = X - phi'.
Outside push: X -> -p i(r), i = 3 i1(mu r)/mu -> r: it pushes the charge toward -z, the neighbour sits at +z and pulls the stars there. Ring push P(R) = -phi'(R)/R. Elements built from r and 1/r^2, so that a uniform push is carried exactly: where the clock is nearly linear X and f obey the same equation, and the step error of plain elements swamped the difference (first run, check (b) off by 2.1)."""
import numpy as np, scipy.sparse as sp; from scipy.sparse.linalg import splu
law = lambda y: y / 2 + np.sqrt(y * y / 4 + y); dlaw = lambda y: 0.5 + (y / 2 + 1) / (2 * np.sqrt(y * y / 4 + y))
class Disc:
    """enclosed mass of an exponential disc of scale length a"""
    def __init__(s, a): s.a = a
    def m(s, r): x = r / s.a; return np.where(x < 1e-3, x * x / 2 - x ** 3 / 3, 1 - (1 + x) * np.exp(-x))
    def dm(s, r): return r / s.a ** 2 * np.exp(-r / s.a)
class Plummer(Disc):
    def m(s, r): return r ** 3 / (r * r + s.a ** 2) ** 1.5
    def dm(s, r): return 3 * r * r * s.a ** 2 / (r * r + s.a ** 2) ** 2.5
def background(b, R, mu, h=0.01, r0=None, far=None):
    """nodes r (falls on R), and at the nodes u, S (zero if mu = 0) and Q outside"""
    r0 = r0 or 1e-3 * min(b.a, 1.0); n = int(np.ceil(np.log(R / r0) / h)); ri = r0 * np.exp(np.arange(n + 1) * np.log(R / r0) / n); far = far or (max(1e3 * R, 1e3) if mu == 0 else max(4 * R, min(8 / mu, 1e3 * R))); k = int(np.ceil(np.log(far / R) / h)); ro = R * np.exp(np.arange(k + 1) * np.log(far / R) / k)
    cum = lambda f, x: np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(x))]); S = 0 * ri; So = 0 * ro
    for it in range(200):
        A = b.m(ri) + mu ** 2 * (cum(ri ** 2 * S, ri) + ri[0] ** 3 * S[0] / 3); u = law(A / ri ** 2); QR = R * R * u[-1] / (1 + u[-1])
        if mu == 0: Qo = QR + 0 * ro; uo = Qo / (ro ** 2 - Qo); break
        So, uo, Qo = outer(ro, QR, mu); Sn = So[0] + (cum(u, ri)[-1] - cum(u, ri)); d = np.abs(Sn - S).max() / Sn.max(); S = Sn
        if d < 1e-12: break
    return ri, ro, u, uo, S, So, Qo
def outer(ro, QR, mu, last=[None, None]):
    """falling solution of S' = -u, Q' = -mu^2 r^2 S with Q(R) = QR, inward by RK4 from S = A exp(-mu r)/r; A by secant in ln"""
    def run(lA):
        n = len(ro); S = np.zeros(n); Q = np.zeros(n); r = ro[-1]; S[-1] = np.exp(lA - mu * (r - ro[0])) / r; u = S[-1] * (mu + 1 / r); Q[-1] = r * r * u / (1 + u); f = lambda r, s, q: (-(q / (r * r - q)), -mu ** 2 * r * r * s)
        for i in range(n - 1, 0, -1):
            a = ro[i]; d = ro[i - 1] - a; k1 = f(a, S[i], Q[i]); k2 = f(a + d / 2, S[i] + d / 2 * k1[0], Q[i] + d / 2 * k1[1]); k3 = f(a + d / 2, S[i] + d / 2 * k2[0], Q[i] + d / 2 * k2[1]); k4 = f(a + d, S[i] + d * k3[0], Q[i] + d * k3[1]); S[i - 1] = S[i] + d / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); Q[i - 1] = Q[i] + d / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            if not Q[i - 1] < 0.999 * ro[i - 1] ** 2: return S, Q, np.inf
        return S, Q, np.log(Q[0] / QR)
    k_ = (len(ro), ro[0], mu); a = last[1] + np.log(QR / last[2]) if last[0] == k_ else np.log(QR / (1 + mu * ro[0])); S, Q, fa = run(a); c = a - (fa if np.isfinite(fa) else 0.5)
    for _ in range(60):
        S, Q, fc = run(c)
        if not np.isfinite(fc): c = 0.5 * (a + c) if np.isfinite(fa) else c - 0.5; continue
        if abs(fc) < 1e-13: break
        n = c - fc * (c - a) / (fc - fa) if np.isfinite(fa) and fc != fa else c - fc; a, fa, c = c, fc, n
    last[:] = [k_, c, QR]; return S, Q / (ro ** 2 - Q), Q
class Galaxy:
    """b: body, R: edge of the held charge, mu: stiffness (per r_M). grow(s): answer to a push growing like exp(s t) (s may be complex); pinned(g): stars held, charge at rest in the surroundings (the static answer)"""
    def __init__(s, b, R, mu=0.0, h=0.01, far=None):
        s.b, s.R, s.mu = b, R, mu; ri, ro, u, uo, S, So, Qo = background(b, R, mu, h, far=far); s.r = r = np.concatenate([ri, ro[1:]]); s.ni = len(ri); s.N = N = len(r); s.u = np.concatenate([u, uo[1:]]); s.S = np.concatenate([S, So[1:]]); x = np.log(r); s.Q = Qo
        g = 0.5 - 0.5 / np.sqrt(3); I = np.arange(N - 1); d = np.diff(x); acc = {k: ([], [], []) for k in "XPMB"}; bw = np.zeros(N)
        for w in (g, 1 - g):
            xx = x[:-1] + w * d; rr = np.exp(xx); a_, b_ = r[:-1], r[1:]; da, db = a_ - b_ ** 3 / a_ ** 2, b_ - a_ ** 3 / b_ ** 2; sh = np.array([(rr - b_ ** 3 / rr ** 2) / da, (rr - a_ ** 3 / rr ** 2) / db]); gr = np.array([(rr + 2 * b_ ** 3 / rr ** 2) / da, (rr + 2 * a_ ** 3 / rr ** 2) / db]); U, SS = s.at(rr); wt = d / 2; ins = I < s.ni - 1; mt = np.where(ins, s.dmt(rr, U, SS), 0)
            for a in range(2):
                bw[I + a] += wt * b.dm(rr) * (gr[a] + 2 * sh[a])                                                       # Int m_b' (f' + 2 f/r) dr
                for c in range(2):
                    for k, v in (("X", rr * (gr[a] * gr[c] / (1 + U) ** 2 + 2 * sh[a] * sh[c] / (1 + U) + mu ** 2 * rr ** 2 * sh[a] * sh[c])), ("P", rr * (gr[a] * gr[c] + 2 * sh[a] * sh[c])), ("M", mt / rr * (gr[a] * gr[c] + 2 * sh[a] * sh[c]))): acc[k][0].append(I + a); acc[k][1].append(I + c); acc[k][2].append(wt * v)
        mat = lambda k: sp.csr_matrix((np.concatenate(acc[k][2]), (np.concatenate(acc[k][0]), np.concatenate(acc[k][1]))), shape=(N, N)).tolil(); KX, KP, M = mat("X"), mat("P"), mat("M"); rm = r[-1]; KX[0, 0] += r[0] / (1 + s.u[0]) ** 2; KP[0, 0] += r[0]; KP[N - 1, N - 1] += 2 * rm; t = mu * rm
        kap = -2 / rm if mu == 0 else -mu * (t * t + 2 * t + 2) / (t * (t + 1)); i1 = lambda y: (y * np.cosh(y) - np.sinh(y)) / y ** 2; ii, di = (rm, 1.0) if mu == 0 else (3 * i1(t) / mu, 3 * (np.sinh(t) / t - 2 * i1(t) / t)); cr = 1 / (1 + s.u[-1]) ** 2; KX[N - 1, N - 1] += -rm ** 2 * cr * kap; s.bx = np.zeros(N); s.bx[-1] = rm ** 2 * cr * (kap * ii - di)
        s.KX, s.KP, s.M = KX.tocsc(), KP.tocsc(), M.tocsc()[:, :s.ni]; s.bw = bw; s.mt = float(b.m(R) * 0 + R * R * s.u[s.ni - 1] - b.m(R))
    def at(s, r): return np.exp(np.interp(np.log(r), np.log(s.r), np.log(s.u))), np.interp(np.log(r), np.log(s.r), s.S)
    def dmt(s, r, u, S): y = u * u / (1 + u); dA = s.b.dm(r) + s.mu ** 2 * r * r * S; return 2 * r * u + r * r * dlaw(y) * (dA / r ** 2 - 2 * y / r) - s.b.dm(r)
    def solve(s, s2, pinned=None):
        """zeta (inside), X, f, alpha for unit push; pinned = g/p: stars held, no alpha"""
        n, N = s.ni, s.N; dt = complex if np.iscomplexobj(s2) else float; J = sp.csr_matrix((np.ones(n), (np.arange(n), np.arange(n))), shape=(n, N)); ri = sp.csr_matrix(s.r[:n, None]); O = None
        A = sp.bmat([[s.M, s.KX, O, O], [s.M, O, s.KP, O], [-s2 * sp.identity(n), J, -J, -ri], [O, O, sp.csr_matrix(s.bw[None]) if pinned is None else O, sp.csr_matrix([[3.0 if pinned is None else 1.0]])]], format="csc", dtype=dt)
        b = np.zeros(n + 2 * N + 1, dt); b[n:n + 0] = 0; b[:N] = s.bx; b[-1] = 0 if pinned is None else -pinned; z = splu(A).solve(b); return z[:n], z[n:n + N], z[n + N:n + 2 * N], z[-1]
    def grow(s, T=None, s2=None): z, X, f, al = s.solve(1 / T ** 2 if s2 is None else s2); return (lambda R: -(np.interp(np.log(R), np.log(s.r), f / s.r) + al)), al, z
    def pinned(s, g=1.0): z, X, f, al = s.solve(0.0, pinned=g); return (lambda R: -(np.interp(np.log(R), np.log(s.r), f / s.r) + al)), z
    def modes(s):
        """zeta_tt = -A zeta + p Xp, dense; frequencies squared, vectors"""
        n = s.ni; Mi = s.M.toarray(); X = -splu(s.KX).solve(Mi); f = -splu(s.KP).solve(Mi); xp = splu(s.KX).solve(s.bx); al = -(s.bw @ f) / 3; A = -(X[:n] - f[:n] - s.r[:n, None] * al[None]); w, V = np.linalg.eig(A); s.f, s.al = f, al; return A, xp[:n], w, V
GYR, KPC, MSUN, G = 3.15576e16, 3.0856775814913673e19, 1.98892e30, 6.6743e-11; A0 = dict(canonical=9.3603e-11, alt=1.1312e-10)
def units(M, foot): rM = np.sqrt(G * M * MSUN / A0[foot]); return rM / KPC, np.sqrt(rM / A0[foot]) / GYR                                                                                # kpc, Gyr
R3 = lambda M: 52.7 * (M / 1e10) ** (1 / 3)

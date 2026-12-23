"""Halos of a held charge round a point mass, and their light bending.
Units: x = mu r, u = pull/a0, S = mu |Xi|/a0, k = mu^2 G M/a0. Inside the charge x^2 u^2/(1+u) = k, k' = S x^2, S' = -u. Outside x^2 F = K, K' = -S x^2, S' = -u, F = u/(1+u).
So the halo depends on kb = mu^2 G M_b/a0 and X alone, for every mu and footing."""
from b_common import *
LX = np.arange(np.log(1e-5), np.log(40.), .004); X_ = np.exp(LX); H_ = .004
Jp = lambda u: u * u / (1 + u)
u_of = lambda y: .5 * (y + np.sqrt(y * y + 4 * y))                  # u^2/(1+u) = y
def rk(f, t, y, h):
    a = f(t, y); b = f(t + h / 2, y + h / 2 * a); c = f(t + h / 2, y + h / 2 * b); d = f(t + h, y + h * c); return y + h / 6 * (a + 2 * b + 2 * c + d)
class Term:
    """CLF3's term. eta(u,S) = int_u^u1 s, s = th min[u/(1+u), J'(u1) - J'(u)], eta(0,S) = S^2/2. The two branches meet at u* = J'(u1)."""
    def __init__(self, th):
        self.th = th; u1 = np.exp(np.linspace(np.log(1e-9), np.log(1e6), 40001)); us = Jp(u1); J = lambda u: np.where(u < 1e-3, u ** 3 / 3 - u ** 4 / 4 + u ** 5 / 5, u * u / 2 - u + np.log1p(u)); I1 = np.where(us < 1e-3, us ** 2 / 2 - us ** 3 / 3 + us ** 4 / 4, us - np.log1p(us)); e0 = th * (I1 + us * (u1 - us) - (J(u1) - J(us))); self.lS = .5 * np.log(2 * e0); self.lu = np.log(u1)
    def u1(self, S): return np.exp(np.interp(np.log(np.maximum(S, 1e-300)), self.lS, self.lu))
    def outside(self, F, S):
        """u and eta_S for a given flux F and S"""
        u1 = self.u1(S); us = Jp(u1); th = self.th; F1 = us / (1 + us) * (1 - th); F2 = u1 / (1 + u1); q = np.clip(F, 0, 1 - 1e-12)
        ua = q / np.maximum(1 - th - q, 1e-12); uc = q / (1 - q)
        lo, hi = us.copy(), u1.copy()                                # middle branch: u/(1+u) - th (J'(u1) - J'(u)) = F, rising in u
        for _ in range(45): m = .5 * (lo + hi); up = m / (1 + m) - th * (us - Jp(m)) < q; lo, hi = np.where(up, m, lo), np.where(up, hi, m)
        um = .5 * (lo + hi); return np.where(q <= F1, ua, np.where(q >= F2, uc, um)), np.where(q <= F1, S, np.where(q >= F2, 0, S * (u1 - um) / np.maximum(u1 - us, 1e-300)))
def outer(term=None, nA=900):
    """at every x: the pairs (u, S) of all outside fields that die away. Integrated inward from S = A e^-x/x"""
    lA = np.linspace(np.log(1e-9), np.log(1e18), nA); n = len(LX); U = np.full((n, nA), np.inf); SS = np.full((n, nA), np.nan); x = X_[-1]; S = np.exp(lA - x) / x; K = S * x * (1 + x)
    lin = K / x ** 2 < 1e-3; S, K = np.where(lin, S, np.nan), np.where(lin, K, np.nan)
    if term is not None:                                             # far away F = (1-th) u: K' = -S x^2, K = (1-th) x^2 u, rate 1/sqrt(1-th)
        b = 1 / np.sqrt(1 - term.th); S = np.exp(lA - b * x) / x; K = (1 - term.th) * S * x * (1 + b * x); lin = (K / x ** 2 < 1e-6) & (S < 1e-6); S, K = np.where(lin, S, np.nan), np.where(lin, K, np.nan)
    def f(t, y):
        x = np.exp(t); q = y[1] / x ** 2; bad = ~(q < 1 - 1e-9)
        if term is None: u = q / (1 - q); eS = y[0]
        else: u, eS = term.outside(np.where(bad, .5, q), np.where(bad, 1., y[0]))
        return np.where(bad, np.nan, np.array([-u * x, -eS * x ** 3]))
    y = np.array([S, K])
    for i in range(n - 1, -1, -1):
        x = X_[i]; q = y[1] / x ** 2
        if term is None: u = q / (1 - q)
        else: u, _ = term.outside(np.where(np.isfinite(q), q, .5), np.where(np.isfinite(q), y[0], 1.))
        g = np.isfinite(q) & (q < 1 - 1e-9) & (q > 0); U[i], SS[i] = np.where(g, u, np.inf), np.where(g, y[0], np.nan); y = np.where(g, y, np.nan); y = rk(f, LX[i], y, -H_)
    return U, SS
class Halos:
    def __init__(self): self.U, self.SS = outer()
    def Sout(self, i, u):
        U, S = self.U[i], self.SS[i]; g = np.isfinite(U) & np.isfinite(S); return np.exp(np.interp(np.log(u), np.log(U[g]), np.log(S[g]), left=np.nan, right=np.nan)) if g.sum() > 5 else np.full(np.shape(u), np.nan)
    def family(self, kb, C):
        """for each constant C (S = kb/x + C at the centre) the places where the outside can be joined: list of (C, i, X)"""
        i0 = int(np.searchsorted(X_, max(1e-5, min(1e-3 * np.sqrt(kb), 1e-3)))); x = X_[i0]; y = np.array([np.full(len(C), kb / x) + C, np.full(len(C), kb)])
        def f(t, y): x = np.exp(t); return np.array([-u_of(y[1] / x ** 2) * x, y[0] * x ** 3])
        out = []; old = None; prev = None; end = int(np.searchsorted(X_, 12.)); self.path = []
        for i in range(i0, end):
            x = X_[i]; u = u_of(np.maximum(y[1], 1e-300) / x ** 2); d = y[0] - self.Sout(i, u); d = np.where(y[0] > 0, d, -1.); XX = u * x * x / kb - 1
            if old is not None:
                for c in np.flatnonzero((old > 0) & (d <= 0)): w = old[c] / (old[c] - d[c]); out.append((C[c], LX[i - 1] + w * H_, prev[c] + w * (XX[c] - prev[c])))
            old, prev = d, XX; y = rk(f, LX[i], y, H_)
        return np.array(out)
    def profile(self, kb, C, lxc):
        """total mass inside x over M_b, out to the edge"""
        i0 = int(np.searchsorted(X_, max(1e-5, min(1e-3 * np.sqrt(kb), 1e-3)))); y = np.array([[kb / X_[i0] + C], [kb]]); f = lambda t, y: np.array([-u_of(y[1] / np.exp(2 * t)) * np.exp(t), y[0] * np.exp(3 * t)]); i1 = int(np.floor((lxc - LX[0]) / H_)); m = []
        for i in range(i0, i1 + 1): m.append(u_of(y[1, 0] / X_[i] ** 2) * X_[i] ** 2 / kb); y = rk(f, LX[i], y, H_)
        return X_[i0:i1 + 1], np.array(m)
def many(H, kb, C, XG, i0, i1, keep=False):
    """all halos at once. kb and C of one shape (any). keep False: where each joins the outside, as (lnx, X) or nan. keep True: total mass over M_b at every step"""
    y = np.array([kb / X_[i0] + C, kb * 1.]); f = lambda t, y: np.array([-u_of(np.maximum(y[1], 1e-300) / np.exp(2 * t)) * np.exp(t), y[0] * np.exp(3 * t)]); L = np.full(kb.shape, np.nan); XE = L.copy(); old = L.copy(); pX = L.copy(); m = []; more = 0
    for i in range(i0, i1):
        u = u_of(np.maximum(y[1], 1e-300) / X_[i] ** 2); XX = u * X_[i] ** 2 / kb - 1
        if keep: m.append(XX + 1)
        else:
            d = np.full(kb.shape, np.nan); w = (XX > .3) & (XX < 3e3) & np.isfinite(XX) & (y[0] > 0)
            if w.any(): d[w] = y[0][w] - H.Sout(i, u[w])
            c = (old > 0) & (d <= 0); more += np.sum(c & np.isfinite(L)); g = c & np.isnan(L); q = old[g] / (old[g] - d[g]); L[g] = LX[i - 1] + q * H_; XE[g] = pX[g] + q * (XX[g] - pX[g]); old, pX = d, XX
        y = rk(f, LX[i], y, H_)
    return (X_[i0:i1], np.array(m)) if keep else (L, XE, more)
def rings(r, m, M, edges):
    """ring averages (by area) of mean surface density inside less that at R, Msun/pc^2. r in kpc, m = total mass inside r over the mass M; all mass within r[-1]"""
    R = np.exp(np.linspace(np.log(edges[0]), np.log(edges[-1]), 241)); R = np.unique(np.r_[R, edges]); dm = np.diff(m); rm = .5 * (r[1:] + r[:-1]); T = np.where(rm[None] > R[:, None], np.sqrt(np.maximum(1 - (R[:, None] / rm[None]) ** 2, 0)), 0); M2 = m[-1] - T @ dm
    I = np.r_[0, np.cumsum((M2[1:] + M2[:-1]) * np.diff(np.log(R)))]; k = np.searchsorted(R, edges); return M * (np.diff(I[k]) - np.diff(M2[k])) / (np.pi * np.diff(edges ** 2)) / 1e6
def law_mass(r, Mb, a0):
    """g r^2/G over M_b for the law on a point mass. r in kpc"""
    y = G * Mb / (r / 1e3) ** 2 / a0; return u_of(y) / y
def nfw(M, Rv, c, n=700):
    r = np.exp(np.linspace(np.log(Rv * 1e-4), np.log(Rv), n)); g = lambda x: np.log1p(x) - x / (1 + x); return r, g(r / Rv * c) / g(c)

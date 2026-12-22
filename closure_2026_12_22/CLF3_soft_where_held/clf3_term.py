"""CLF3: the term of FROZEN_CRITERIA.md section 2 and its halos. Lengths in 1/mu, pulls in a0: x = mu r, S = mu |Xi|/a0, u = |grad Xi|/a0, m = G M_b mu^2/a0. In these units one theta has one family of halos; footing and mu enter only through m.
eta(u, S) = int_u^u1 s, s = theta min[u/(1+u), J'(u1) - J'(u)], theta Th(u1) = S^2/2.  Flux F = u - H_u = u/(1+u) - s.  d eta/dS = S W, W = (u1 - max(u, ux))/(u1 - ux), ux = u1^2/(1+u1).
Outside: S' = -u, (x^2 F)' = -x^2 S W. Integrated inward from x = 30, where the falling solution is the one that grows, so no root search is needed."""
import numpy as np
Jp = lambda u: u * u / (1 + u); law = lambda n: n / 2 + np.sqrt(n * n / 4 + n)
def Th(u): u = np.asarray(u, float); return np.where(u < 1e-3, u ** 3 * (2 / 3 - 5 * u / 4 + 9 * u * u / 5), u - np.log1p(u) - u * u / (2 * (1 + u) ** 2))
_u = np.geomspace(1e-14, 1e4, 60001); _lt, _lu = np.log(Th(_u)), np.log(_u)
def u1of(S, th): return np.exp(np.interp(np.log(np.maximum(S, 1e-300) ** 2 / (2 * th)), _lt, _lu))
def flux(u, S, th): u1 = u1of(S, th); return u / (1 + u) - np.where(u < u1, th * np.minimum(u / (1 + u), Jp(u1) - Jp(u)), 0)
def uof(f, S, th):
    """pull from the flux f; the three pieces are inverted in closed form"""
    u1 = u1of(S, th); ux = u1 * u1 / (1 + u1); c = f + th * Jp(u1); b = np.sqrt((1 - c) ** 2 + 4 * th * c) - (1 - c); u2 = np.where(c < 1, 4 * th * c / np.maximum(np.sqrt((1 - c) ** 2 + 4 * th * c) + (1 - c), 1e-300), b) / (2 * th)
    f1 = f / (1 - th); ua = np.where(f1 < 1, f1 / np.maximum(1 - f1, 1e-12), np.inf); uc = np.where(f < 1, f / np.maximum(1 - f, 1e-12), np.inf); u = np.where(ua <= ux, ua, np.where(u2 <= u1, u2, uc)); return u, np.clip((u1 - np.maximum(u, ux)) / (u1 - ux), 0, 1)
def outside(lnA, th, key=True, x0=30.0, xmin=2e-3, h=1.0):
    """S, u, flux charge Q = x^2 F on the grid x (falling) for every far amplitude A"""
    x = np.concatenate([np.arange(x0, 1, -0.01 * h), np.exp(np.arange(0, np.log(xmin), -0.004 * h))]); A = np.exp(np.asarray(lnA, float)); S = A * np.exp(-x0) / x0; u = S * (1 + 1 / x0); inv = (lambda f, s: uof(f, s, th)) if key else (lambda f, s: (np.where(f < 1, f / np.maximum(1 - f, 1e-12), np.inf), 1.0))
    P = x0 ** 2 * (flux(u, S, th) if key else u / (1 + u)); O = np.zeros((3, len(x), len(A))); O[:, 0] = S, u, P; dead = np.zeros(len(A), bool)
    def d(X, S, P): u, W = inv(P / X ** 2, S); return -u, -X * X * S * W
    for i in range(len(x) - 1):
        a, b = x[i], x[i + 1]; dx = b - a
        with np.errstate(all="ignore"):
            k1 = d(a, S, P); k2 = d(a + dx / 2, S + dx / 2 * k1[0], P + dx / 2 * k1[1]); k3 = d(a + dx / 2, S + dx / 2 * k2[0], P + dx / 2 * k2[1]); k4 = d(b, S + dx * k3[0], P + dx * k3[1]); S = S + dx / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); P = P + dx / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]); dead |= ~np.isfinite(S) | (P / b ** 2 >= 0.999); S = np.where(dead, np.nan, S); P = np.where(dead, np.nan, P); O[:, i + 1] = S, inv(P / b ** 2, S)[0], P
    return x, O
def family(th, n=481, h=1.0):
    """for every A: the point x_c where u first reaches u1(S) coming in, and the charge Q there (constant further in)"""
    lnA = np.linspace(np.log(1e-9), np.log(300.0), n); x, (S, u, P) = outside(lnA, th, h=h); hit = u >= u1of(S, th); xc = np.full(n, np.nan); Q = xc.copy(); Sc = xc.copy()
    for j in range(n):
        i = np.where(hit[:, j])[0]
        if len(i) and i[0] > 0:
            i = i[0]; r = lambda k: np.log(u[k, j] / u1of(S[k, j], th)); w = r(i - 1) / (r(i - 1) - r(i)); w = min(max(w, 0), 1); xc[j] = np.exp((1 - w) * np.log(x[i - 1]) + w * np.log(x[i])); Q[j] = P[i, j]; Sc[j] = (1 - w) * S[i - 1, j] + w * S[i, j]
    return lnA, x, S, u, P, xc, Q, Sc
def inside_ok(m, R, SR, th, n=600):
    """smallest u/u1(S) from 1e-3 R to R for a round point body on the law, and where"""
    r = np.geomspace(1e-3 * R, R, n); g = law(m / r ** 2); d = np.concatenate([np.cumsum((0.5 * (g[1:] + g[:-1]) * np.diff(r))[::-1])[::-1], [0]]); q = g / u1of(SR + d, th); i = int(np.argmin(q)); return q[i], r[i] / R
def halo(m, th, fam, inside=True):
    """largest halo of a round point body m. Charge inside R on the law is exactly m/u (u = pull at R), so R^2 = q (q + m)/m. Between R and x_c the clock is unstiff with constant charge q: u/(1+u) = q/x^2.
    returns R, u at R, S at R, q, x_c, and whether the law's inside condition (not the meeting at R) sets the edge; R = 0 if no halo"""
    lnA, x, S, u, P, xc, Q, Sc = fam; ok = np.isfinite(xc); la, lx, lq, ls = lnA[ok], np.log(xc[ok]), np.log(Q[ok]), np.log(Sc[ok])
    def at(a):
        X, q, s = (np.exp(np.interp(a, la, v)) for v in (lx, lq, ls)); R = np.sqrt(q * (q + m) / m)
        if R >= X: return R, m / q, s, q, X
        k = np.sqrt(q); G = lambda y: 0.5 * k * np.log((y + k) / (y - k)); e = q / m; w = np.sqrt(1 + e) + 1; return R, m / q, s + 0.5 * k * np.log(w * w / e) - G(X), q, X
    def good(a, ins):
        R, uR, SR, q, X = at(a); return R <= X * (1 + 1e-10) and (not ins or inside_ok(m, R, SR, th)[0] >= 1 - 1e-3)
    def edge(ins):
        lo, hi = la[0], la[-1]
        if not good(lo, ins): return None
        for _ in range(60): c = (lo + hi) / 2; lo, hi = (c, hi) if good(c, ins) else (lo, c)
        return at(lo)
    a = edge(False); b = edge(True) if inside else a
    return (0.0,) * 5 + (True,) if b is None else b + (b[0] < 0.999 * a[0],)

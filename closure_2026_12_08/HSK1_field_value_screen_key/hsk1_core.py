"""HSK1 core: the law's W_Q, the screen profile, the self-consistent key sigma (R1) and the matter-only key (R0).

Units SI. The key is u = sigma / sigma*, sigma* = g_s sigma_hat, sigma_hat = G Msun e^{-mR} / R (criteria section 2).
R1 solves (*) for w = u - u_m - u_env on a log-r grid:
    w_xx + w_x - m^2 r^2 w = r^2 Lam(r) |S'(u)|,   Lam = W_Q(g_N) / (2 alpha sigma_hat^2),   x = ln r
with w_x = 0 at the inner end and the Yukawa condition w_x = -(1 + m r) w at the outer end, by damped Newton with a
homotopy in the back-reaction strength. kappa = 1/2 and 5.41 FITTED. Adopts nothing.
"""
import math
import numpy as np
from scipy.linalg import solve_banded
from scipy.special import expit

G, MS, AU = 6.6743e-11, 1.98892e30, 1.495978707e11
PC = 3.0856775814913673e16
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
DELTA_U = 1e-3                                            # departure D1 (see DEPARTURES.md)


def nu(y):
    return 0.5 + np.sqrt(0.25 + 1.0 / np.asarray(y, float))


def WQ(g, a0):
    """W_Q(g) = a0^2 Q(g^2/a0^2) - g^2 = a0^2 int_0^y 2 y'(nu(y') - 1) dy' (closed form; KW checks it)."""
    y = np.asarray(g, float) / a0
    s = np.sqrt(y * y + 4 * y)
    d = 4 * y / (s + y)                                   # s - y, without cancellation
    return a0 * a0 * (y + (y + 2) * d / 2 - 2 * np.log1p(y + d / 2))      # ln((y+2+s)/2), s = y + d


def w0(y):
    """d(y nu)/dy - 1 = W_Q''/2 in TWA1's normalisation, exactly 1 / (2 y^2 q (q + 1/2)^2) with q = sqrt(1/4 + 1/y)."""
    y = np.asarray(y, float); q = np.sqrt(0.25 + 1.0 / y)
    return 1.0 / (2 * y * y * q * (q + 0.5) ** 2)


def WQp(g, a0):
    """dW_Q/dg = 2 g (nu - 1)."""
    g = np.asarray(g, float)
    return 2 * g * (nu(g / a0) - 1)


def Sprof(u, n):
    """S = 1/(1+u^n), S', S'' (stable, through S(1-S)); S = 1 and S' = S'' = 0 for u <= 0."""
    u = np.asarray(u, float)
    if math.isinf(n):
        S = np.where(u > 1 + 1e-12, 0.0, 1.0)
        return S, np.zeros_like(u), np.zeros_like(u)
    u = np.maximum(u, 0.0)
    with np.errstate(divide="ignore"):
        lu = np.log(np.maximum(u, 1e-300))
    S = expit(-n * lu)
    big = u >= 1
    ub = np.where(big, u, 1.0); us = np.where(big, 0.0, u)
    q = S * (1 - S)
    # u >= 1: through S(1-S); u < 1: through powers of u (finite as u -> 0 for every n >= 1)
    Sp = np.where(big, -(n / ub) * q, -n * us ** (n - 1) * S * S)
    Spp = np.where(big, (n / (ub * ub)) * q * (-(n - 1) + 2 * n * (1 - S)),
                   n * S * S * (-(n - 1) * (us ** (n - 2) if n >= 2 else 0.0 * us) + 2 * n * us ** (2 * n - 2) * S))
    neg = np.asarray(u) <= 0                              # the key's sign: S = 1, S' = S'' = 0 for sigma <= 0
    Sp = np.where(neg, 0.0, Sp); Spp = np.where(neg, 0.0, Spp)
    if DELTA_U > 0:                                       # D1: S' made C^1 at sigma = 0 over 0 < u < DELTA_U (matters for n = 1 only)
        t = np.clip(np.asarray(u) / DELTA_U, 0.0, 1.0); sm = t * t * (3 - 2 * t); dsm = 6 * t * (1 - t) / DELTA_U
        Spp = Spp * sm + Sp * dsm; Sp = Sp * sm
    return S, Sp, Spp


def sig_hat(R, m):
    return G * MS * math.exp(-m * R) / R


def u_matter(r, M, R, m):
    """Matter-only key of a point mass M (Msun): (M)(R/r) e^{-m(r-R)}."""
    return M * (R / r) * np.exp(-m * (r - R))


def u_env(rho_msun_pc3, R, m):
    rho = rho_msun_pc3 * MS / PC ** 3
    return 4 * math.pi * G * rho / (m * m * sig_hat(R, m))


class Grid:
    def __init__(s, m, r_in=0.05 * AU, N=4000, r_out=None):
        r_out = r_out or max(30.0 / m, 1e5 * AU)
        s.x = np.linspace(math.log(r_in), math.log(r_out), N)
        s.r = np.exp(s.x)
        s.h = s.x[1] - s.x[0]
        s.m = m


def solve_R1(grid, M, R, n, alpha, a0, uenv=0.0, w0=None, tol=1e-10, taus=None):
    """Self-consistent key. Returns dict(u, w, S, ok, resid, iters)."""
    r, h, m = grid.r, grid.h, grid.m
    N = r.size
    um = u_matter(r, M, R, m) + uenv
    gN = G * M * MS / r ** 2
    sh = sig_hat(R, m)
    Lam = WQ(gN, a0) / (2 * alpha * sh * sh) * r * r       # r^2 Lam (dimensionless)
    mr2 = (m * r) ** 2
    # banded operator for w_xx + w_x - m^2 r^2 w
    lo = np.full(N, 1 / h ** 2 - 1 / (2 * h))
    up = np.full(N, 1 / h ** 2 + 1 / (2 * h))
    di = -2 / h ** 2 - mr2
    # inner Neumann (ghost w_{-1} = w_1); outer Yukawa (ghost w_{N} = w_{N-2} - 2h (1 + m r_N) w_{N-1})
    up0 = lo[0] + up[0]
    loN = lo[-1] + up[-1]
    diN_extra = -2 * h * (1 + m * r[-1]) * up[-1]

    def Lw(w):
        out = di * w
        out[1:] += lo[1:] * w[:-1]
        out[:-1] += up[:-1] * w[1:]
        out[0] += (up0 - up[0]) * w[1]
        out[-1] += (loN - lo[-1]) * w[-2] + diN_extra * w[-1]
        return out

    w = np.zeros(N) if w0 is None else w0.copy()
    taus = taus if taus is not None else np.concatenate([np.logspace(-12, 0, 49)])
    it_tot = 0
    for tau in taus:
        for it in range(200):
            u = np.maximum(um + w, 1e-300)
            S, Sp, Spp = Sprof(u, n)
            F = Lw(w) - tau * Lam * (-Sp)
            J_di = di + tau * Lam * Spp
            J_di = J_di.copy(); J_di[-1] += diN_extra
            ab = np.zeros((3, N))
            ab[0, 1:] = up[:-1]; ab[0, 1] = up0
            ab[1] = J_di
            ab[2, :-1] = lo[1:]; ab[2, -2] = loN
            dw = solve_banded((1, 1), ab, -F)
            # damping: keep u positive and reduce the residual
            nF = np.linalg.norm(F)
            lam = 1.0
            for _ in range(40):
                wt = w + lam * dw
                ut = um + wt
                if np.all(ut > 0):
                    St, Spt, _ = Sprof(ut, n)
                    Ft = Lw(wt) - tau * Lam * (-Spt)
                    if np.linalg.norm(Ft) <= (1 - 1e-4 * lam) * nF or nF == 0:
                        break
                lam *= 0.5
            w = wt
            it_tot += 1
            scale = np.max(np.abs(tau * Lam * Sp)) + np.max(np.abs(Lw(w))) + 1e-300
            if np.linalg.norm(Ft) / math.sqrt(N) <= tol * scale and np.max(np.abs(lam * dw)) <= 1e-12 * (1 + np.max(np.abs(w))):
                break
        else:
            return dict(ok=False, tau=tau, u=um + w, w=w, iters=it_tot)
    u = um + w
    S, Sp, Spp = Sprof(u, n)
    F = Lw(w) - Lam * (-Sp)
    scale = np.max(np.abs(Lam * Sp)) + np.max(np.abs(Lw(w))) + 1e-300
    return dict(ok=True, u=u, w=w, S=S, resid=float(np.max(np.abs(F)) / scale), iters=it_tot, um=um)


def layer_radius(r, u):
    """Outermost r with u >= 1 (log-interpolated); None if u < 1 everywhere."""
    idx = np.where(u >= 1)[0]
    if idx.size == 0:
        return None
    i = idx[-1]
    if i == r.size - 1:
        return float(r[-1])
    lu0, lu1 = math.log(u[i]), math.log(max(u[i + 1], 1e-300))   # u may dip below 0 just outside the layer
    t = lu0 / (lu0 - lu1)
    return float(math.exp(math.log(r[i]) + t * (math.log(r[i + 1]) - math.log(r[i]))))


def solve_R1_ptc(grid, M, R, n, alpha, a0, uenv=0.0, w0=None, tol=1e-10, maxit=4000, dt0=1e-6):
    """Self-consistent key by pseudo-transient continuation on the gradient flow of the sigma energy
    E[w] = int [r w_x^2 + m^2 r^3 w^2 - 2 Lam r S(u)] dx  (bounded below: 0 <= S <= 1), dE/dw = -2 r F, so the flow
    dw/dt = r F descends E and its steady states are the solutions of (*). Implicit Euler with Newton's Jacobian and
    the SER time-step rule; ends with plain Newton (dt -> inf). Returns dict(u, w, S, ok, resid, iters, E)."""
    r, h, m = grid.r, grid.h, grid.m
    N = r.size
    um = u_matter(r, M, R, m) + uenv
    gN = G * M * MS / r ** 2
    sh = sig_hat(R, m)
    Lam = WQ(gN, a0) / (2 * alpha * sh * sh) * r * r
    mr2 = (m * r) ** 2
    lo = np.full(N, 1 / h ** 2 - 1 / (2 * h)); up = np.full(N, 1 / h ** 2 + 1 / (2 * h)); di = -2 / h ** 2 - mr2
    up0 = lo[0] + up[0]; loN = lo[-1] + up[-1]; diN_extra = -2 * h * (1 + m * r[-1]) * up[-1]

    def Lw(w):
        out = di * w
        out[1:] += lo[1:] * w[:-1]; out[:-1] += up[:-1] * w[1:]
        out[0] += (up0 - up[0]) * w[1]; out[-1] += (loN - lo[-1]) * w[-2] + diN_extra * w[-1]
        return out

    def resid(w):
        S, Sp, Spp = Sprof(um + w, n)
        return Lw(w) + Lam * Sp, S, Sp, Spp

    def energy(w):
        S, _, _ = Sprof(um + w, n)
        wx = np.gradient(w, h)
        return float(np.sum(r * wx ** 2 + mr2 * r * w ** 2 - 2 * Lam * r * S) * h)

    w = np.zeros(N) if w0 is None else w0.copy()
    F, S, Sp, Spp = resid(w)
    dt = dt0; nF0 = np.linalg.norm(F); nFp = nF0; Ecur = energy(w)
    for it in range(maxit):
        Jd = di + Lam * Spp
        ab = np.zeros((3, N))
        ab[0, 1:] = up[:-1]; ab[0, 1] = up0
        ab[1] = Jd - 1.0 / (r * dt); ab[1, -1] += diN_extra
        ab[2, :-1] = lo[1:]; ab[2, -2] = loN
        dw = solve_banded((1, 1), ab, -F)
        wn = w + dw
        # keep u >= 0 (the key of a positive source is positive; a step through zero is halved)
        Fn, S, Sp, Spp = resid(wn)
        nF = np.linalg.norm(Fn); En = energy(wn)
        if (En > Ecur + 1e-12 * abs(Ecur) and nF > nFp) or not np.isfinite(nF):   # reject: the flow must descend
            dt *= 0.1; continue
        w, F, Ecur = wn, Fn, En
        dt = min(dt * max(0.5, min(10.0, nFp / max(nF, 1e-300))), 1e30); nFp = nF
        scale = np.max(np.abs(Lam * Sp)) + np.max(np.abs(Lw(w))) + 1e-300
        if np.max(np.abs(F)) <= tol * scale:
            return dict(ok=True, u=um + w, w=w, S=S, resid=float(np.max(np.abs(F)) / scale), iters=it + 1, um=um, E=energy(w))
    scale = np.max(np.abs(Lam * Sp)) + np.max(np.abs(Lw(w))) + 1e-300
    return dict(ok=False, u=um + w, w=w, S=S, resid=float(np.max(np.abs(F)) / scale), iters=maxit, um=um, E=energy(w))


def S_lower_bound(r, M, alpha, a0):
    """D2, the budget lemma: for every static solution of (*) with sigma decreasing outward (healthy sign),
    int r^4 W_Q(g_N) dS <= alpha (G M)^2 (from d(r^4 u'^2/2)/dr = r^4 u' (Lam |S'| + m^2 u) <= -r^4 Lam dS/dr and
    r^4 u'^2 -> R^2 e^{2mR} at the centre). Since r^4 W_Q grows outward, 1 - S(r) <= alpha (G M)^2 / (r^4 W_Q(g_N(r)))."""
    r = np.asarray(r, float); M = np.asarray(M, float) * MS; gN = G * M / r ** 2
    return np.clip(1.0 - alpha * (G * M) ** 2 / (r ** 4 * WQ(gN, a0)), 0.0, 1.0)

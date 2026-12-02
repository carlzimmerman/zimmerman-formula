"""famE / e_screens.py -- the perturbation operators of the family-E screens around a point mass, from each member's action.

A screen is described by the diagonal stiffness of the scalar's perturbation operator around the Sun's own background,
    div( Z grad dphi ) = 0,   Z = Z_rr(r) rhat rhat + Z_perp(r) (1 - rhat rhat),   Z -> 1 far outside the screen,
so a mode dphi = f(r) P_l obeys  (r^2 Z_rr f')' = l(l+1) Z_perp f.  Lengths are in units of the screening radius r_s.

Members (derivations in RESULT.md and e2_transfer_1d.py's checks):
 cubic Galileon (flat; Nicolis-Rattazzi-Trincherini 2009), L = -(1/2)(d pi)^2 - (1/Lambda^3)(d pi)^2 box pi + coupling:
     exact background  w = pi'/r = (Lambda^3/4)(sqrt(1 + (rV/r)^3) - 1);  Z_rr = sqrt(1+x^3),  Z_perp = (1 + x^3/4)/sqrt(1+x^3),  x = rV/r
 k-mouflage, K(X) with K'(X) = 1 + (X/X_K)^m: background K'(q^2) q = flux/r^2; with u = q/q_K, u (1 + u^(2m)) = 2 (r_K/r)^2,
     Z_rr = d(K' q)/dq = 1 + (2m+1) u^(2m),  Z_perp = K' = 1 + u^(2m)
 Newtonian-keyed isotropic coefficient (E3), Z = 1 + (|grad Phi_N|/g_s)^(n/2) = 1 + (r_s/r)^n, isotropic.
"""
import numpy as np
from scipy.integrate import solve_ivp


def Z_galileon(r):
    x3 = (1.0 / np.asarray(r, float)) ** 3
    S = np.sqrt(1 + x3)
    return S, (1 + x3 / 4) / S


def _u_kmouf(r, m):
    r = np.asarray(r, float)
    rhs = 2.0 / r ** 2
    # solve u (1 + u^(2m)) = rhs by Newton in log u
    u = np.where(rhs < 1, rhs, rhs ** (1.0 / (2 * m + 1)))
    for _ in range(80):
        g = u * (1 + u ** (2 * m)) - rhs
        dg = 1 + (2 * m + 1) * u ** (2 * m)
        u = np.maximum(u - g / dg, u * 0.1)
    return u


def Z_kmouflage(r, m=1.0):
    u = _u_kmouf(r, m)
    return 1 + (2 * m + 1) * u ** (2 * m), 1 + u ** (2 * m)


def Z_isotropic(r, n=1.5):
    z = 1 + (1.0 / np.asarray(r, float)) ** n
    return z, z


def Z_none(r):
    o = np.ones_like(np.asarray(r, float))
    return o, o


def local_exponent(Zf, r0, l, h=1e-4):
    """regular power-law exponent of the mode equation where Z_rr ~ a r^-n, Z_perp ~ b r^-n (deep inside)."""
    zr1, zp1 = Zf(r0 * (1 - h))
    zr2, zp2 = Zf(r0 * (1 + h))
    n = -(np.log(zr2) - np.log(zr1)) / (np.log(1 + h) - np.log(1 - h))
    zr, zp = Zf(r0)
    beta = l * (l + 1) * zp / zr
    # a p (p + 1 - n) = l(l+1) b  ->  p^2 + (1-n) p - beta = 0
    disc = (1 - n) ** 2 + 4 * beta
    return float((-(1 - n) + np.sqrt(disc)) / 2), float(n), float(zp / zr)


def mode_solution(Zf, l, rmin=1e-6, rmax=1e4, rtol=1e-10):
    """regular solution integrated outward in s = ln r; returns s-grid, f, df/dr normalised so that f -> r^l + d r^-(l+1)."""
    p0, _, _ = local_exponent(Zf, rmin, l)
    # state y = (f, g) with g = r^2 Z_rr f'
    def rhs(s, yv):
        r = np.exp(s)
        zr, zp = Zf(r)
        f, g = yv
        return [r * g / (r ** 2 * zr), r * l * (l + 1) * zp * f]
    zr0, _ = Zf(rmin)
    y0 = [rmin ** p0, rmin ** 2 * zr0 * p0 * rmin ** (p0 - 1)]
    sgrid = np.linspace(np.log(rmin), np.log(rmax), 4001)
    sol = solve_ivp(rhs, (sgrid[0], sgrid[-1]), y0, t_eval=sgrid, rtol=rtol, atol=1e-300, method="LSODA")
    r = np.exp(sol.t)
    f, g = sol.y
    zr, _ = Zf(r)
    fp = g / (r ** 2 * zr)
    # far field: f = c r^l + d r^-(l+1) -> from f and f' at the last point
    R, F, Fp = r[-1], f[-1], fp[-1]
    c = (Fp * R + (l + 1) * F) / ((2 * l + 1) * R ** l)
    d = (l * F - Fp * R) * R ** (l + 1) / (2 * l + 1)
    return r, f / c, fp / c, d / c, p0


def transfer(Zf, l, r_eval, rmin=1e-6, rmax=1e4):
    """force and potential transfer factors at r_eval (units r_s): ratio to the unscreened external mode c r^l."""
    r, f, fp, d, p0 = mode_solution(Zf, l, rmin=min(rmin, 0.01 * np.min(r_eval)), rmax=rmax)
    lr = np.log(r)
    fe = np.interp(np.log(r_eval), lr, f)
    fpe = np.interp(np.log(r_eval), lr, fp)
    T_force = fpe / (l * np.asarray(r_eval) ** (l - 1))
    T_pot = fe / np.asarray(r_eval) ** l
    return T_force, T_pot, d, p0


# ---------------------------------------------------------------- E3 in variational form: the key's back-reaction
def e3b_background(r, n=2.0, alpha=1.0):
    """static first integrals of  L = -[ |grad Psi|^2 + |grad phi|^2 + Z(Y) |grad phi|^2 ] - 2 rho (Psi + alpha phi) (x 1/8 pi G)
    with Z = Y^m, m = n/4, Y = (Psi' r_s^2)^2 (units G M = 1, r_s = 1): (1 + m Z phi'^2/Psi'^2) Psi' = 1/r^2, (1 + Z) phi' = alpha/r^2."""
    r = np.asarray(r, float)
    m = n / 4.0
    Psi = 1.0 / r ** 2
    for _ in range(200):
        Z = (Psi ** 2) ** m
        phi = alpha / (r ** 2 * (1 + Z))
        new = (1.0 / r ** 2) / (1 + m * Z * phi ** 2 / Psi ** 2)
        if np.max(np.abs(new / Psi - 1)) < 1e-14:
            Psi = new
            break
        Psi = 0.5 * Psi + 0.5 * new
    Z = (Psi ** 2) ** m
    phi = alpha / (r ** 2 * (1 + Z))
    return Psi, phi, Z


def e3b_matrices(r, n=2.0, alpha=1.0):
    m = n / 4.0
    Psi, phi, Z = e3b_background(r, n, alpha)
    a = m * Z * phi ** 2 / Psi ** 2
    Mrr = np.array([[1 + a + 2 * m * (m - 1) * Z * phi ** 2 / Psi ** 2, 2 * m * Z * phi / Psi],
                    [2 * m * Z * phi / Psi, 1 + Z]])
    Mpp = np.array([[1 + a, 0 * r], [0 * r, 1 + Z]])
    return Mrr, Mpp


def e3b_transfer(l, r_eval, n=2.0, alpha=1.0, rmax=1e4, nstep=24000):
    """two-field l-mode BVP: (r^2 Mrr F')' = l(l+1) Mpp F, F = (dPsi, dphi); regular at 0; at infinity dPsi -> 0 r^l, dphi -> r^l.
    Fixed-step RK4 in s = ln r on the linear system y = (F, G), G = r^2 Mrr F', both regular starts at once.
    Returns transfer factors (force, potential) of the physical potential dPsi + alpha dphi, of alpha dphi alone, and of dPsi."""
    r_eval = np.asarray(r_eval, float)
    rmin = min(0.05 * float(np.min(r_eval)), 10 ** (-6.0 / n))
    s0, s1 = np.log(rmin), np.log(rmax)
    h = (s1 - s0) / nstep
    sk = s0 + h * np.arange(2 * nstep + 1) / 2.0            # grid and midpoints
    Mrr, Mpp = e3b_matrices(np.exp(sk), n, alpha)
    Minv = np.linalg.inv(np.moveaxis(Mrr, 2, 0))             # (K, 2, 2)
    Mp = np.moveaxis(Mpp, 2, 0)
    rk = np.exp(sk)
    L = l * (l + 1)

    def f(k, Y):                                               # Y: (4, 2)
        F, G = Y[:2], Y[2:]
        return np.concatenate([Minv[k] @ G / rk[k], rk[k] * L * (Mp[k] @ F)])
    pphi = (-(1 - n) + np.sqrt((1 - n) ** 2 + 4 * L)) / 2
    F0 = np.array([[rmin ** l, 0.0], [0.0, rmin ** pphi]])
    Fp0 = np.array([[l * rmin ** (l - 1), 0.0], [0.0, pphi * rmin ** (pphi - 1)]])
    G0 = rmin ** 2 * Mrr[:, :, 0] @ Fp0
    Y = np.concatenate([F0, G0]) / np.abs(F0).max(axis=0)[None, :]
    keep = np.zeros((nstep + 1, 4, 2))
    keep[0] = Y
    for j in range(nstep):
        k = 2 * j
        k1 = f(k, Y)
        k2 = f(k + 1, Y + 0.5 * h * k1)
        k3 = f(k + 1, Y + 0.5 * h * k2)
        k4 = f(k + 2, Y + h * k3)
        Y = Y + h / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
        keep[j + 1] = Y
    r = rk[::2]
    F = keep[:, :2, :]
    G = keep[:, 2:, :]
    Fp = np.einsum("kij,kjm->kim", Minv[::2], G) / r[:, None, None] ** 2
    R = r[-1]
    C = (Fp[-1] * R + (l + 1) * F[-1]) / ((2 * l + 1) * R ** l)      # (field, solution)
    w = np.linalg.solve(C, np.array([0.0, 1.0]))
    Fc = F @ w
    Fpc = Fp @ w
    lr = np.log(r)
    out = {}
    for key, (v, vp) in {"physical": (Fc[:, 0] + alpha * Fc[:, 1], Fpc[:, 0] + alpha * Fpc[:, 1]),
                         "phi_only": (alpha * Fc[:, 1], alpha * Fpc[:, 1]), "Psi_leak": (Fc[:, 0], Fpc[:, 0])}.items():
        out[key] = (np.interp(np.log(r_eval), lr, vp) / (l * r_eval ** (l - 1)), np.interp(np.log(r_eval), lr, v) / r_eval ** l)
    return out

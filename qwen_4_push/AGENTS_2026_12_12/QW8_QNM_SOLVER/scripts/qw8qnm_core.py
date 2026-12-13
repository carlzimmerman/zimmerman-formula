"""QW8_QNM_SOLVER -- core instruments.

S1  Schwarzschild (Lambda = 0) QNM solver, INWARD shooting in the tortoise
    variable w = r + 2M ln((r-2M)/2M) from an outgoing asymptotic series at
    r = rstart down to w0, with the eigenvalue condition "no outgoing admixture
    at the horizon".  Inward integration is the conditioning choice: the
    outgoing admixture is amplified toward the horizon (outward integration
    buries it under the decaying branch -- the QW8_STRONG_LAB failure).

S2  SdS (Lambda > 0) attempts, kept as rerunnable artifacts of the OPEN step:
    S2a one-ended shooting in r, two-term Frobenius start at the black-hole
        horizon, projection onto the two local branches (r_c - r)^{+-b} at
        r = r_c(1-frac);
    S2b two-ended Frobenius matching in s = atanh(2x-1) (kept for the record).

Units G = c = 1, M = 1 (horizon r = 2 at Lambda = 0).
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

# ---------------------------------------------------------------- potentials
def f_sch(r):
    return 1.0 - 2.0/r


def V_rw_sch(r, ell):
    return f_sch(r)*(ell*(ell+1)/r**2 - 6.0/r**3)


def V_scalar_sch(r, ell):
    return f_sch(r)*ell*(ell+1)/r**2


def w_of_r(r):
    return r + 2.0*np.log((r-2.0)/2.0)


def r_of_w(w):
    r = 2.0 + 2.0*np.exp((w-2.0)/2.0)
    for _ in range(200):
        rn = 2.0 + 2.0*np.exp((w-r)/2.0)
        if abs(rn-r) <= 1e-16*abs(r):
            return rn
        r = rn
    return r


# ---------------------------------------------------------------- series
def asy_coeffs(om, K):
    """c_k, k = 0..K, of the outgoing series psi = e^{i om w} sum c_k r^-k.

    Recursion from  f^2 S'' + f(f' + 2 i om) S' - V S = 0  with f = 1 - 2/r
    (V = f[l(l+1)/r^2 - 6/r^3] for the axial sector; the l(l+1) and 6/r^3
    terms enter the same powers, so this recursion is ell-independent up to
    the -6/r^3 piece which is already in the fixed coefficients below; the
    ell-dependence is carried by the 6 -> (l(l+1) ... ) replacement in V.
    Here the l(l+1)/r^2 term cancels against nothing at the orders used for
    c_1..c_3, so a general-ell recursion is used.
    """
    raise NotImplementedError


def asy_coeffs_rw(om, ell, K):
    """Recursion coefficients for V = f[ell(ell+1)/r^2 - 6/r^3] (axial)."""
    c = np.zeros(K+1, dtype=complex)
    c[0] = 1.0


    v2 = ell*(ell+1)                 # V = v2 u^2 + v3 u^3 + v4 u^4
    v3 = -(6.0 + 2.0*ell*(ell+1))
    v4 = 12.0
    for m in range(2, K+2):
        def g(i):
            return c[i] if 0 <= i <= K else 0.0
        # coefficient of u^m of  f^2 S'' + f(f'+2iom) S' - V S
        rest = 0.0
        rest += (m-2)*(m-1)*g(m-2)
        rest += -4.0*(m-3)*(m-2)*g(m-3)
        rest += 4.0*(m-4)*(m-3)*g(m-4)
        rest += 4j*om*(m-2)*g(m-2)
        rest += -2.0*(m-3)*g(m-3)
        rest += 4.0*(m-4)*g(m-4)
        rest += -v2*g(m-2)
        rest += -v3*g(m-3)
        rest += -v4*g(m-4)
        if m-1 <= K:
            c[m-1] = rest/(2j*om*(m-1))
    if v3 == 0.0 and v2:
        pass
    return c


def asy_coeffs_scalar(om, ell, K):
    """V = f ell(ell+1)/r^2 = L u^2 - 2L u^3, L = ell(ell+1)."""
    L = ell*(ell+1)
    c = np.zeros(K+1, dtype=complex)
    c[0] = 1.0
    for m in range(2, K+2):
        def g(i):
            return c[i] if 0 <= i <= K else 0.0
        rest = 0.0
        rest += (m-2)*(m-1)*g(m-2)
        rest += -4.0*(m-3)*(m-2)*g(m-3)
        rest += 4.0*(m-4)*(m-3)*g(m-4)
        rest += 4j*om*(m-2)*g(m-2)
        rest += -2.0*(m-3)*g(m-3)
        rest += 4.0*(m-4)*g(m-4)
        rest += -L*g(m-2)
        rest += 2.0*L*g(m-3)
        if m-1 <= K:
            c[m-1] = rest/(2j*om*(m-1))
    return c


def out_start(om, r, K, ell, scalar=False):
    """value and d/dw of e^{i om w} S(r), S = sum c_k r^-k."""
    c = asy_coeffs_scalar(om, ell, K) if scalar else asy_coeffs_rw(om, ell, K)
    u = 1.0/r
    S = sum(c[k]*u**k for k in range(K+1))
    Sp = -sum(c[k]*k*u**(k+1) for k in range(K+1))
    E = np.exp(1j*om*w_of_r(r))
    return E*S, E*(1j*om*S + f_sch(r)*Sp), c


def residual_s1(om, ell=2, scalar=False, rstart=80.0, K=25, w0=-60.0,
                rtol=1e-13, atol=1e-30):
    V = (lambda r: V_scalar_sch(r, ell)) if scalar else (lambda r: V_rw_sch(r, ell))
    fo, dfo, _ = out_start(om, rstart, K, ell, scalar)
    y0 = [fo, dfo, rstart]

    def rhs(w, y):
        psi, chi, r = y
        return [chi, -(om**2 - V(r))*psi, f_sch(r)]

    w1 = w_of_r(rstart)
    s = solve_ivp(rhs, (w1, w0), y0, method='DOP853', rtol=rtol, atol=atol)
    if not s.success:
        raise RuntimeError(s.message)
    psi, chi = s.y[0][-1], s.y[1][-1]
    Eo = np.exp(1j*om*w0); dEo = 1j*om*Eo
    Ei = np.exp(-1j*om*w0); dEi = -1j*om*Ei
    W = Ei*dEo - dEi*Eo
    A = (psi*dEi - chi*Ei)/(-W)      # outgoing amplitude at the horizon
    B = (psi*dEo - chi*Eo)/W
    return A, B


def newton_s1(om0, ell=2, scalar=False, rstart=80.0, K=25, iters=40,
              tol=1e-13, verbose=False):
    om = complex(om0)
    h = 1e-6
    for it in range(iters):
        A, B = residual_s1(om, ell, scalar, rstart, K)
        Ah, _ = residual_s1(om+h, ell, scalar, rstart, K)
        Am, _ = residual_s1(om-h, ell, scalar, rstart, K)
        d = (Ah-Am)/(2*h)
        step = A/d
        om -= step
        if verbose:
            print("    it %2d  %.14f %+.14f i  |A|=%.3e |step|=%.2e"
                  % (it, om.real, om.imag, abs(A), abs(step)))
        if abs(step) < tol*abs(om):
            break
    A, B = residual_s1(om, ell, scalar, rstart, K)
    return om, abs(A), abs(B)


# ---------------------------------------------------------------- SdS pieces
def f_sds(r, Lam):
    return 1.0 - 2.0/r - Lam*r**2/3.0


def fp_sds(r, Lam):
    return 2.0/r**2 - 2.0*Lam*r/3.0


def fpp_sds(r, Lam):
    return -4.0/r**3 - 2.0*Lam/3.0


def V_sds(r, Lam, ell):
    return f_sds(r, Lam)*(ell*(ell+1)/r**2 - 6.0/r**3)


def Vp_sds(r, Lam, ell):
    h = 1e-6*r
    return (V_sds(r+h, Lam, ell) - V_sds(r-h, Lam, ell))/(2*h)


def horizons(Lam):
    rh = brentq(lambda r: f_sds(r, Lam), 1.5, 3.0, xtol=1e-15)
    rc = brentq(lambda r: f_sds(r, Lam), 3.0, 3.0/np.sqrt(Lam)*1.0000001, xtol=1e-15)
    return rh, rc


def local(y, s, g1):
    return y**s*(1.0+g1*y), y**s*(s/y*(1.0+g1*y) + g1)


def resid_s2a(om, Lam, ell=2, frac=0.01, yfrac=1e-6, rtol=1e-13, atol=1e-25):
    """One-ended shooting in r; returns the non-outgoing amplitude ratio B/A."""
    rh, rc = horizons(Lam)
    D = rc - rh
    f1h = fp_sds(rh, Lam); f2h = fpp_sds(rh, Lam)/2.0; V1h = Vp_sds(rh, Lam, ell)
    f1c = -fp_sds(rc, Lam); f2c = fpp_sds(rc, Lam)/2.0; V1c = -Vp_sds(rc, Lam, ell)
    a = -1j*om/f1h
    g1h = -(3*a*f2h/f1h - V1h/f1h**2)/(2*a+1)
    y0 = yfrac*D
    psi0, dpsi0 = local(y0, a, g1h)

    def rhs(r, y):
        ff = f_sds(r, Lam); fp = fp_sds(r, Lam)
        return [y[1], -(fp*y[1] + (om**2 - V_sds(r, Lam, ell))*y[0]/ff)/ff]

    yend = frac*rc
    s = solve_ivp(rhs, (rh+y0, rc-yend), [psi0, dpsi0], method='DOP853',
                  rtol=rtol, atol=atol)
    if not s.success:
        raise RuntimeError(s.message)
    psi, psir = s.y[0][-1], s.y[1][-1]
    b = -1j*om/f1c
    g1c = -(3*b*f2c/f1c - V1c/f1c**2)/(2*b+1)
    uo, duo = local(yend, b, g1c)
    ui, dui = local(yend, -b, g1c)
    W = ui*(-duo) - (-dui)*uo
    B = (psi*(-duo) - psir*uo)/W
    A = (psi*(-dui) - psir*ui)/(-W)
    return B/A


def newton_s2a(om0, Lam, ell=2, frac=0.01, iters=20, tol=1e-12, verbose=False):
    om = complex(om0)
    h = 1e-7
    for it in range(iters):
        F = resid_s2a(om, Lam, ell, frac)
        d = (resid_s2a(om+h, Lam, ell, frac) - resid_s2a(om-h, Lam, ell, frac))/(2*h)
        step = F/d
        om -= step
        if verbose:
            print("    it %2d  %.12f %+.12f i  |F|=%.3e |step|=%.2e"
                  % (it, om.real, om.imag, abs(F), abs(step)))
        if abs(step) < tol*abs(om):
            break
    return om, abs(resid_s2a(om, Lam, ell, frac))

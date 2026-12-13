"""QW9_QNM_LEAVER -- core instruments.

S1  truncated-asymptotic shooting for the Schwarzschild-de Sitter axial
    (Regge-Wheeler, l=2) quasinormal mode.

    The QW8_QNM_SOLVER S1 construction (inward integration from a far start in
    the tortoise variable w, eigenvalue condition = vanishing of the outgoing
    amplitude at the black-hole horizon) carried to Lambda > 0 with the far
    start placed at a FINITE R_far deep inside the static patch,

        R_far = min(60 M, r_c/2),

    instead of at the cosmological horizon.  The outgoing local solution at
    R_far is psi = 1, psi_w = y with the Riccati/WKB log-derivative

        y = i w + sum_{n=1..N} s_n(r) / (i w)^n ,

    the s_n derived SYMBOLICALLY from the Riccati equation
    s_1 = V/2,  s_{k+1} = -(s_k' + sum_{j=1}^{k-1} s_j s_{k-j})/2,  ' = f d/dr
    (they are omega-independent, so one symbolic build serves every solve).
    Then

        psi ~ e^{+i w w} [1 + O(exp(-2 |Im w| (r_c - R_far)))]

    i.e. the frequency computed this way equals the exact SdS QNM up to an
    exponentially small truncation.  That is the quantity the R_far scan
    measures; the QW8 far-horizon projection floor y_end^{-2|Im w|/f'(r_c)}
    does not appear because nothing is projected at r_c.

    Integration is IN r_*, not in r: the state is (psi, psi_w, r) and
    dr/dw = f(r), which is regular through the near-horizon region.

L1  Leaver recurrence artifact (Lambda = 0): the 4-term recurrence for the
    series psi = e^{i w r} x^{-2 i w} sum a_n x^n, x = 1 - 2/r, derived
    symbolically.  It is printed and its (degenerate) minimal-solution
    condition is reported -- see DEPARTURES.md D1.

Units G = c = 1, M = 1 (horizon r_h -> 2 at Lambda = 0).  No a0 anywhere.
"""
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

R_SYM = sp.symbols('r')
LAM_SYM = sp.symbols('Lambda')

# ------------------------------------------------------------------ potentials
def f_sds(r, Lam):
    return 1.0 - 2.0/r - Lam*r**2/3.0

def fp_sds(r, Lam):
    return 2.0/r**2 - 2.0*Lam*r/3.0

def fpp_sds(r, Lam):
    return -4.0/r**3 - 2.0*Lam/3.0

def V_rw(r, Lam):
    """frozen axial potential V = f[l(l+1)/r^2 - 6M/r^3], l=2."""
    return f_sds(r, Lam)*(6.0/r**2 - 6.0/r**3)

def V_vector(r, Lam):
    """twin T1 mutation: drop -6M/r^3 (massless vector potential)."""
    return f_sds(r, Lam)*6.0/r**2

def V_massfunction(r, Lam):
    """sensitivity: V_mf = f[l(l+1)/r^2 - 6 m(r)/r^3] = V_rw - Lambda f."""
    return V_rw(r, Lam) - Lam*f_sds(r, Lam)

def horizons(Lam):
    """r_h in (2M,3M), r_c in (3M, 3/sqrt(Lambda)); None for r_c at Lambda=0."""
    if Lam == 0.0:
        return 2.0, np.inf
    rh = brentq(lambda x: f_sds(x, Lam), 2.0*(1+1e-13), 3.0, xtol=1e-15)
    rc = brentq(lambda x: f_sds(x, Lam), 3.0,
                3.0/np.sqrt(Lam)*(1-1e-13), xtol=1e-15)
    return rh, rc

# ------------------------------------------------------- symbolic Riccati build
_CACHE = {}

def _build_riccati(nmax):
    """s_1..s_nmax as sympy expressions in (r, Lambda).  Cached."""
    if nmax in _CACHE:
        return _CACHE[nmax]
    f = 1 - 2/R_SYM - LAM_SYM*R_SYM**2/3
    V = sp.cancel(f*(6/R_SYM**2 - 6/R_SYM**3))
    dstar = lambda e: sp.cancel(f*sp.diff(e, R_SYM))
    s = {1: sp.cancel(V/2)}
    for k in range(1, nmax):
        cross = sum(s[j]*s[k-j] for j in range(1, k))
        s[k+1] = sp.cancel(-(dstar(s[k]) + sp.cancel(cross))/2)
    _CACHE[nmax] = s
    return s

def riccati_numeric(nmax):
    s = _build_riccati(nmax)
    return {k: sp.lambdify((R_SYM, LAM_SYM), v, 'numpy') for k, v in s.items()}

# -------------------------------------------------------------------- tortoise
class Tortoise:
    """w(r) = int dr/f for f = 1 - 2/r - Lambda r^2/3, by partial fractions."""
    def __init__(self, Lam):
        self.Lam = Lam
        if Lam == 0.0:
            self.rh, self.rc, self.roots, self.A = 2.0, np.inf, None, None
            return
        self.rh, self.rc = horizons(Lam)
        self.r3 = -(self.rh + self.rc)          # third root of the cubic
        self.roots = [self.rh, self.rc, self.r3]
        self.A = [1.0/fp_sds(x, Lam) for x in self.roots]

    def w(self, r):
        if self.Lam == 0.0:
            return r + 2.0*np.log((r-2.0)/2.0)
        return sum(a*np.log(abs(r-x)) for a, x in zip(self.A, self.roots))

    def r(self, w):
        if self.Lam == 0.0:
            r = 2.0 + 2.0*np.exp((w-2.0)/2.0)
            for _ in range(100):
                rn = 2.0 + 2.0*np.exp((w-r)/2.0)
                if abs(rn-r) < 1e-15*abs(r):
                    return rn
                r = rn
            return r
        r = 0.5*(self.rh + self.rc)
        for _ in range(300):
            F = self.w(r) - w
            dF = 1.0/f_sds(r, self.Lam)
            rn = r - F/dF
            if rn <= self.rh:
                rn = 0.5*(r+self.rh)
            if rn >= self.rc:
                rn = 0.5*(r+self.rc)
            if abs(rn-r) < 1e-15*abs(r):
                return rn
            r = rn
        return r

def y_logderiv(R, Lam, om, FN, N):
    """Riccati/WKB log-derivative psi_w/psi at r=R (outgoing branch)."""
    y = 1j*om
    for k in range(1, N+1):
        y = y + FN[k](R, Lam)/(1j*om)**k
    return y

# ------------------------------------------------------------------- S1 solver
def far_radius(Lam, Rmax=60.0, frac=0.5):
    rh, rc = horizons(Lam)
    if not np.isfinite(rc):
        return Rmax
    return min(Rmax, frac*rc)

def resid_s1(om, Lam, FN, N=12, R=None, delta=1e-10, rtol=1e-13,
             atol=1e-30, Vfun=V_rw):
    """Residual = outgoing amplitude / ingoing amplitude at r_h+delta.

    Zero <=> pure ingoing wave at the black-hole horizon."""
    rh, rc = horizons(Lam)
    if R is None:
        R = far_radius(Lam)
    if not (rh + 1.0 < R < rc):
        raise ValueError("R_far=%r outside the static patch (%r,%r)" % (R, rh, rc))
    T = Tortoise(Lam)
    y = y_logderiv(R, Lam, om, FN, N)
    wR = T.w(R)
    wh = T.w(rh + delta)

    def rhs(w, z):
        psi, chi, r = z
        return [chi, -(om**2 - Vfun(r, Lam))*psi, f_sds(r, Lam)]

    sol = solve_ivp(rhs, (wR, wh), [1.0+0j, y, R], method='DOP853',
                    rtol=rtol, atol=atol)
    if not sol.success:
        raise RuntimeError("S1 integration failed: " + sol.message)
    psi, chi, r_end = sol.y[0][-1], sol.y[1][-1], sol.y[2][-1]

    # two-term Frobenius projection onto e^{+-i omega w} at the horizon end:
    # psi = A_out e^{i om w} (1 + g1 y) + A_in e^{-i om w} (1 + g1 y), y = r-r_h
    a = 1j*om/fp_sds(rh, Lam)
    f1 = fp_sds(rh, Lam)
    f2 = fpp_sds(rh, Lam)/2.0
    h = 1e-6*max(rh, 1.0)
    V1 = (Vfun(rh+h, Lam) - Vfun(rh-h, Lam))/(2*h)
    g1 = -(3*a*f2/f1 - V1/f1**2)/(2*a + 1)
    # projection point: use the ANALYTIC r_h + delta (the integrated r state can
    # differ from it by ~1e-16, which makes (r-r_h)^a explode for a<0)
    yy = delta

    # Project on the exact local plane waves e^{+i om w}, e^{-i om w}.  At
    # y = r-r_h ~ 1e-10 the O(y) corrections to the exponents are ~ 1e-10, so
    # this basis is exact to that order and has the smallest dynamic range
    # (a Frobenius form in (r-r_h)^{+-a} gives the same numbers only after a
    # cancellation that costs ~1e-7 -- see DEPARTURES D4).
    eo = np.exp(1j*om*wh)
    uo, duo = eo, 1j*om*eo
    ei = np.exp(-1j*om*wh)
    ui, dui = ei, -1j*om*ei
    W = ui*duo - uo*dui
    A_out = (psi*dui - chi*ui)/W
    A_in = (psi*duo - chi*uo)/(-W)
    return A_out/A_in

def newton_s1(om0, Lam, FN, N=12, R=None, delta=1e-10, rtol=1e-13,
              tol=1e-12, iters=80, h=1e-5, Vfun=V_rw, maxstep=0.2):
    """Damped Newton in the complex plane on the S1 residual.

    The finite-difference step is h=1e-5 (at h=1e-7 the derivative is polluted
    by the WKB residual when |F| is already small), the step is capped at
    maxstep*|omega| and backtracked until |F| decreases."""
    om = complex(om0)
    F = resid_s1(om, Lam, FN, N, R, delta, rtol, Vfun=Vfun)
    for it in range(iters):
        dF = (resid_s1(om+h, Lam, FN, N, R, delta, rtol, Vfun=Vfun)
              - resid_s1(om-h, Lam, FN, N, R, delta, rtol, Vfun=Vfun))/(2*h)
        if abs(dF) < 1e-300:
            break
        step = F/dF
        if abs(step) > maxstep*abs(om):
            step = step*(maxstep*abs(om)/abs(step))
        lam = 1.0
        Ft = F
        for _ in range(20):
            trial = om - lam*step
            Ft = resid_s1(trial, Lam, FN, N, R, delta, rtol, Vfun=Vfun)
            if abs(Ft) < abs(F) or abs(lam*step) < tol*abs(om):
                break
            lam *= 0.5
        om = trial
        F = Ft
        if abs(lam*step) < tol*abs(om):
            break
    return om, abs(F), it

# --------------------------------------------- QW8-style r_c projection (T5/K7)
def resid_projection(om, Lam, frac=0.01, yfrac=1e-6, rtol=1e-13, atol=1e-25,
                     Vfun=V_rw):
    """QW8_QNM_SOLVER S2a: outward shooting from r_h, projection onto the two
    local branches (r_c-r)^{+-b} at r = r_c(1-frac).  b = -i om/f'(r_c).
    Returns the non-outgoing amplitude ratio B/A.  Negative twin T5."""
    rh, rc = horizons(Lam)
    if not np.isfinite(rc):
        raise ValueError("projection instrument needs Lambda > 0")
    f1h, f2h = fp_sds(rh, Lam), fpp_sds(rh, Lam)/2.0
    f1c, f2c = -fp_sds(rc, Lam), fpp_sds(rc, Lam)/2.0
    h = 1e-6*rh
    V1h = (Vfun(rh+h, Lam)-Vfun(rh-h, Lam))/(2*h)
    V1c = (Vfun(rc+h, Lam)-Vfun(rc-h, Lam))/(2*h)
    a = -1j*om/f1h
    g1h = -(3*a*f2h/f1h - V1h/f1h**2)/(2*a+1)
    y0 = yfrac*(rc-rh)
    psi0 = y0**a*(1+g1h*y0)
    dpsi0 = y0**a*(a/y0*(1+g1h*y0) + g1h)

    def rhs(r, z):
        return [z[1], -(fp_sds(r, Lam)*z[1] + (om**2-Vfun(r, Lam))*z[0]/f_sds(r, Lam))/f_sds(r, Lam)]

    yend = frac*rc
    sol = solve_ivp(rhs, (rh+y0, rc-yend), [psi0, dpsi0], method='DOP853',
                    rtol=rtol, atol=atol)
    if not sol.success:
        raise RuntimeError(sol.message)
    psi, psir = sol.y[0][-1], sol.y[1][-1]
    b = -1j*om/f1c
    g1c = -(3*b*f2c/f1c - V1c/f1c**2)/(2*b+1)

    def loc(y, s):
        return y**s*(1+g1c*y), y**s*(s/y*(1+g1c*y) + g1c)

    uo, duo = loc(yend, b)
    ui, dui = loc(yend, -b)
    W = ui*duo - uo*dui
    B = (psi*duo - psir*uo)/W
    A = (psi*dui - psir*ui)/(-W)
    return B/A

def newton_projection(om0, Lam, frac=0.01, iters=25, tol=1e-10, h=1e-7):
    om = complex(om0)
    F = resid_projection(om, Lam, frac)
    for it in range(iters):
        dF = (resid_projection(om+h, Lam, frac)
              - resid_projection(om-h, Lam, frac))/(2*h)
        step = F/dF
        om -= step
        F = resid_projection(om, Lam, frac)
        if abs(step) < tol*abs(om):
            break
    return om, abs(F), it

# --------------------------------------------------------- Leaver recurrence (L1)
def leaver_recurrence():
    """Exact 4-term recurrence coefficients for Lambda = 0 (symbolic).

    psi = e^{i w r} x^{-2 i w} S(x), x = 1 - 2/r, S = sum a_n x^n:
        alpha_n a_{n+1} + beta_n a_n + gamma_n a_{n-1} + delta_n a_{n-2} = 0
    with alpha_n = (n+1)(n+1-4 i w) and the rest as returned.  Derived from
    A(x) S'' + B(x) S' + C(x) S = 0 with A = x(1-x)^3.
    Returns (coeff functions, A,B,C polynomials as sympy).
    """
    if 'leaver' in _CACHE:
        return _CACHE['leaver']
    x, om = sp.symbols('x omega')
    r = 2/(1-x)
    rx = sp.simplify(sp.diff(r, x))
    V = sp.simplify(x*(6/r**2 - 6/r**3))
    P = sp.simplify(1/x - 2/(1-x))
    Q = sp.simplify(rx**2*(om**2 - V)/x**2)
    L = sp.simplify(sp.I*om*rx - 2*sp.I*om/x)       # d/dx log E
    Lp = sp.simplify(sp.diff(L, x))
    B = sp.cancel(2*L + P)
    C = sp.cancel(Lp + L**2 + P*L + Q)
    m = sp.simplify(x*(1-x)**3)
    A4 = sp.Poly(sp.expand(sp.cancel(m)), x)
    B3 = sp.Poly(sp.expand(sp.cancel(m*B)), x)
    C2 = sp.Poly(sp.expand(sp.cancel(m*C)), x)
    def coeff(n, w):
        al = (n+1)*(n+1-4j*w)
        be = (-3*n*n - 2*n - 3 + 16j*w*n + 6j*w + 24*w*w)
        ga = (3*(n-1)*(n-2) + (n-1)*(7-16j*w) + (-20*w*w-10j*w))
        de = (-(n-2)*(n-3) + (n-2)*(-3+4j*w) + (3+4j*w+4*w*w))
        return al, be, ga, de
    _CACHE['leaver'] = (coeff, A4, B3, C2)
    return coeff, A4, B3, C2

def leaver_condition(om, N=400, seed=1.0):
    """Minimal-solution condition of the 4-term recurrence, via the downward
    ratio recursion r_{n-1} = -(al_n/r_{n+1} + be_n + ga_n r_n)/(de_n r_n),
    with a_1 = -C_0/B_0 from the n=0 equation.  Returns the complex residual
    a_1 (al_1/r_2 + be_1) + ga_1.  Zero would be a QNM of this recurrence."""
    coef = leaver_recurrence()[0]
    B0 = 1 - 4j*om
    C0 = 24*om*om + 6j*om - 3
    rr = {N+1: complex(seed), N: complex(seed)}
    for n in range(N, 1, -1):
        al, be, ga, de = coef(n, om)
        rr[n-1] = -(al/rr[n+1] + be + ga*rr[n])/(de*rr[n])
    al, be, ga, de = coef(1, om)
    a1 = -C0/B0
    return a1*(al/rr[2] + be) + ga

# --------------------------------------------------------------------- eikonal
def eikonal_symbolic():
    """C5/K4: exact photon sphere and eikonal coefficient (sympy, residual 0)."""
    r, L, om = sp.symbols('r Lambda omega', positive=True)
    f = 1 - 2/r - L*r**2/3
    fp = sp.diff(f, r)
    eq = sp.simplify(r*fp - 2*f)
    rph = sp.solve(sp.Eq(eq, 0), r)
    # b_c = r/sqrt(f) at r=3
    bc2 = sp.simplify(r**2/f).subs(r, 3)
    bc = sp.simplify(sp.sqrt(bc2))
    # eikonal frequency shift: Omega_c = f'(r_ph)/ (2 sqrt(f)) ... use
    # Omega_c = sqrt(f(r_ph))/r_ph * l  ->  d ln Omega_c/d Lambda
    Om = sp.sqrt(f)/r
    dOm = sp.simplify(sp.diff(Om, L).subs(r, 3)/Om.subs(r, 3))
    return eq, rph, bc, sp.simplify(dOm)

# --------------------------------------------------------------------- footings
def footing_diagnostics(H0_kmsMpc=67.40, OmL=0.6847):
    """Diagnostic only: the record's registered footing identification."""
    G = 6.67430e-11
    c = 2.99792458e8
    Mpc = 3.0856775814913673e22
    H0 = H0_kmsMpc*1e3/Mpc
    rho_crit = 3*H0**2/(8*np.pi*G)
    a0_can = 0.5*c*np.sqrt(G*OmL*rho_crit)
    a0_alt = 0.5*c*np.sqrt(G*rho_crit)
    Z = 2*np.sqrt(8*np.pi/3)
    return dict(a0_canonical=a0_can, a0_alt=a0_alt,
                H_can_kmsMpc=Z*a0_can/c*Mpc/1e3,
                H_alt_kmsMpc=Z*a0_alt/c*Mpc/1e3,
                H0_sqrtOmL=H0_kmsMpc*np.sqrt(OmL),
                pooled_mean_kmsMpc=0.5*(Z*a0_can/c + Z*a0_alt/c)*Mpc/1e3)

def lambda_record():
    """Lambda = 3 Omega_L H0^2 / c^2 (record: bhs1_numbers.py lines 33-36)."""
    G = 6.67430e-11
    c = 2.99792458e8
    Msun = 1.98841e30
    Mpc = 3.0856775814913673e22
    H0 = 67.40e3/Mpc
    OmL = 0.6847
    Lam = 3*OmL*H0**2/c**2
    out = dict(Lambda_m2=Lam, H0_kmsMpc=67.40, OmL=OmL)
    for name, m in [('M87*', 6.5e9), ('Sgr A*', 4.0e6), ('30 Msun', 30.0)]:
        rg = G*m*Msun/c**2
        out['Lambda_rg2_' + name.replace(' ', '_')] = Lam*rg**2
        out['rg_m_' + name.replace(' ', '_').replace('*', 'star')] = rg
    return out

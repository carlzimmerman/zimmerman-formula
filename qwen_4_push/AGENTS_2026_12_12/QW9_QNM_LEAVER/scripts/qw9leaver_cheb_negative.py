"""QW9_QNM_LEAVER -- S2: independent Chebyshev spectral collocation instrument.

Domain [r_h, R_far], x mapped to [-1, 1], ansatz

    psi = (r - r_h)^p Phi(x),     p = -i omega / f'(r_h)   (ingoing at r_h),

with Phi a Chebyshev polynomial of degree N_spec-1.  Collocation:

  * N_spec-1 interior rows: the ODE f^2 psi'' + f f' psi' + (omega^2 - V) psi = 0
  * 1 row at r = R_far: the outgoing Robin condition
        psi_r/psi = y(R_far)/f(R_far),
    with the same Riccati log-derivative y as S1 (the only shared input),
  * N_spec unknowns (the Phi node values); regularity at r_h is automatic.

The eigenvalue condition is det M(omega) = 0.  S2 never reads an S1 number: its
starting guess is the anchor plus a coarse Lambda continuation of its own.

This instrument is a different discretisation (global spectral vs shooting), so
agreement between S1 and S2 is a discretisation-independent check.
"""
import numpy as np


def cheb_D(N):
    """Chebyshev-Gauss-Lobatto differentiation matrix on [-1,1]."""
    j = np.arange(N)
    x = np.cos(np.pi*j/(N-1))
    c = np.ones(N)
    c[0] = 2.0
    c[-1] = 2.0
    c = c*(-1.0)**j
    X = np.tile(x, (N, 1))
    dX = X - X.T
    D = np.outer(c, 1.0/c)/(dX + np.eye(N))
    D = D - np.diag(np.sum(D, axis=1))
    return D, x


def build_matrix(om, Lam, R, Nspec, FN, Nw, Vfun, core):
    """Row-equilibrated collocation matrix M(omega); rows Nspec-1 interior + Robin."""
    D, x = cheb_D(Nspec)
    rh, rc = core.horizons(Lam)
    if not (rh < R < rc):
        raise ValueError("R_far=%r outside the static patch" % R)
    L = R - rh
    r = rh + 0.5*L*(x + 1.0)                 # x=-1 -> rh, x=+1 -> R
    y = r - rh
    f = core.f_sds(r, Lam)
    fp = core.fp_sds(r, Lam)
    V = Vfun(r, Lam)
    p = -1j*om/core.fp_sds(rh, Lam)          # ingoing exponent at r_h
    # Phi_r = (2/L) Phi_x ; Phi_rr = (4/L^2) Phi_xx
    Dx = D*(2.0/L)
    Dxx = (D @ D)*(4.0/L**2)
    # psi = y^p Phi ;  psi_r = p y^(p-1) Phi + y^p Phi_r
    # psi_rr = p(p-1) y^(p-2) Phi + 2p y^(p-1) Phi_r + y^p Phi_rr
    M = np.zeros((Nspec, Nspec), dtype=complex)
    rows = 0
    for j in range(0, Nspec-1):   # ODE at all nodes except the horizon node
        A = f[j]**2
        B = f[j]*fp[j]
        C = (om**2 - V[j])
        # coefficients on Phi_j, Phi'_j, Phi''_j
        c0 = A*(p*(p-1)*y[j]**(p-2)) + B*(p*y[j]**(p-1)) + C*y[j]**p
        c1 = A*(2.0*p*y[j]**(p-1)) + B*y[j]**p
        c2 = A*y[j]**p
        M[rows, :] = c0*np.eye(Nspec)[j] + c1*Dx[j, :] + c2*Dxx[j, :]
        rows += 1
    # Robin at r = R (x = +1, node 0)
    yR = core.y_logderiv(R, Lam, om, FN, Nw)
    j = 0
    lhs = (p/y[j])*np.eye(Nspec)[j] + Dx[j, :] - (yR/f[j])*np.eye(Nspec)[j]
    M[rows, :] = lhs
    rows += 1
    # row equilibration
    scale = np.max(np.abs(M), axis=1)
    scale[scale == 0] = 1.0
    M = (M.T/scale).T
    return M

def det_resid(om, Lam, R, Nspec, FN, Nw, Vfun, core, ref=None):
    """Complex log-determinant of the collocation matrix (slogdet, scaled).

    det M(omega) is analytic in omega; log det is analytic away from the branch
    cut and its zeros are exactly the QNM condition.  Working in log form keeps
    a 30x30 complex determinant inside double precision."""
    M = build_matrix(om, Lam, R, Nspec, FN, Nw, Vfun, core)
    sign, logabs = np.linalg.slogdet(M)
    lg = logabs + np.log(sign)
    if ref is not None:
        lg = lg - ref
    return lg

def newton_s2(om0, Lam, R, Nspec, FN, Nw, Vfun, core, tol=1e-10, iters=60, h=1e-7):
    """Newton on log det M(omega) = 0."""
    om = complex(om0)
    ref = det_resid(om, Lam, R, Nspec, FN, Nw, Vfun, core)
    F = det_resid(om, Lam, R, Nspec, FN, Nw, Vfun, core, ref)
    for it in range(iters):
        dF = (det_resid(om+h, Lam, R, Nspec, FN, Nw, Vfun, core, ref)
              - det_resid(om-h, Lam, R, Nspec, FN, Nw, Vfun, core, ref))/(2*h)
        step = F/dF
        om -= step
        F = det_resid(om, Lam, R, Nspec, FN, Nw, Vfun, core, ref)
        if abs(step) < tol*abs(om):
            break
    return om, abs(F), it

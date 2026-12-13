"""QW9_QNM_LEAVER -- S2: independent OUTWARD-shooting instrument.

S1 integrates inward (from R_far to the horizon) and tests the outgoing
admixture at the horizon: the conditioning direction is "the unwanted branch is
amplified toward the horizon".

S2 integrates OUTWARD (from the horizon to R_far) with a two-term Frobenius
start on the ingoing branch, and tests at R_far whether the numerical
log-derivative psi_w/psi equals the outgoing Riccati log-derivative y_+(R_far).
The unwanted (outgoing) branch is exponentially small at R_far, so S2 resolves
a quantity of order exp(-2|Im omega|(R_far - r_h)) ~ 4e-5 -- still far above
roundoff.  The two instruments therefore use opposite integration directions,
opposite conditioning, and independent residual functions; they share only the
ODE and the Riccati formula for y_+.

(The Chebyshev collocation variant -- qw9leaver_cheb_negative.py -- is kept as a
documented negative: its N x N collocation determinant varies smoothly through
the anchor with no zero.  See DEPARTURES.md D2.)
"""
import numpy as np
from scipy.integrate import solve_ivp


def resid_s2_out(om, Lam, FN, core, N=12, R=None, delta=1e-10,
                 rtol=1e-13, atol=1e-30, Vfun=None):
    """Residual = (psi_w/psi)(R_far) - y_+(R_far), for the solution that is
    purely ingoing at r_h+delta."""
    if Vfun is None:
        Vfun = core.V_rw
    rh, rc = core.horizons(Lam)
    if R is None:
        R = core.far_radius(Lam)
    if not (rh + 1.0 < R < rc):
        raise ValueError("R_far=%r outside the static patch" % R)
    T = core.Tortoise(Lam)
    f1 = core.fp_sds(rh, Lam)
    f2 = core.fpp_sds(rh, Lam)/2.0
    h = 1e-6*max(rh, 1.0)
    V1 = (Vfun(rh+h, Lam)-Vfun(rh-h, Lam))/(2*h)
    a = -1j*om/f1                       # ingoing exponent at the horizon
    g1 = -(3*a*f2/f1 - V1/f1**2)/(2*a+1)
    y0 = delta
    psi0 = y0**a*(1+g1*y0)
    dpsi0 = y0**a*(a/y0*(1+g1*y0) + g1)   # d/dr at the horizon end
    w0 = T.w(rh+y0)
    w1 = T.w(R)

    def rhs(w, z):
        psi, chi, r = z
        return [chi, -(om**2 - Vfun(r, Lam))*psi, core.f_sds(r, Lam)]

    sol = solve_ivp(rhs, (w0, w1), [psi0, dpsi0, rh+y0], method='DOP853',
                    rtol=rtol, atol=atol)
    if not sol.success:
        raise RuntimeError("S2 integration failed: " + sol.message)
    psi, chi = sol.y[0][-1], sol.y[1][-1]
    yplus = core.y_logderiv(R, Lam, om, FN, N)
    return chi/psi - yplus


def newton_s2(om0, Lam, FN, core, N=12, R=None, delta=1e-10, rtol=1e-13,
              tol=1e-12, iters=60, h=1e-7, Vfun=None):
    om = complex(om0)
    F = resid_s2_out(om, Lam, FN, core, N, R, delta, rtol, Vfun=Vfun)
    for it in range(iters):
        dF = (resid_s2_out(om+h, Lam, FN, core, N, R, delta, rtol, Vfun=Vfun)
              - resid_s2_out(om-h, Lam, FN, core, N, R, delta, rtol, Vfun=Vfun))/(2*h)
        step = F/dF
        om -= step
        F = resid_s2_out(om, Lam, FN, core, N, R, delta, rtol, Vfun=Vfun)
        if abs(step) < tol*abs(om):
            break
    return om, abs(F), it

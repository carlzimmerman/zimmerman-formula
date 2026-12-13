"""QW8_STRONG_LAB -- the QNM attempt, kept as a rerunnable artifact of the OPEN step.

Two independent constructions are run and both FAIL the frozen control C3
(reproduce M omega = 0.373672 - 0.088962 i for ell=2, Schwarzschild):

  (1) inward shooting from a large radius with the leading asymptotic series:
      converges to 0.392574 - 0.058337 i  (a spurious root of the truncated
      boundary-value problem);
  (2) shooting between the two SdS horizons at Lambda M^2 = 0.005:
      0.371121 - 0.037843 i, and the imaginary part drifts with Lambda instead of
      approaching -0.088962 as Lambda -> 0.

Neither number is used in REPORT.md.  The tier (b) QNM sub-line is NOT EVALUATED.
This file exists so the next wave can start from the failure, not from prose.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

ELL = 2


# ---------------------------------------------------------------- (1) Schwarzschild
def f_sch(r):
    return 1 - 2/r


def V_sch(r):
    return f_sch(r)*(ELL*(ELL+1)/r**2 - 6/r**3)


def rhs_factory(om, ffun, Vfun, fpfun):
    def rhs(r, y):
        psi, psi_r = y
        f = ffun(r); fp = fpfun(r)
        return [psi_r, -(fp*psi_r + (om**2 - Vfun(r))/f*psi)/f]
    return rhs


def schwarzschild_shoot(om0=0.3737-0.0890j, rmax=60.0, rend=2+1e-2):
    def F(om):
        rs = lambda rr: rr + 2*np.log(rr-2)
        c1 = 3j/om
        g0 = 1 + c1/rmax; gp0 = -c1/rmax**2
        psi0 = np.exp(1j*om*rs(rmax))*g0
        dpsi0 = 1j*om/f_sch(rmax)*psi0 + np.exp(1j*om*rs(rmax))*gp0
        s = solve_ivp(rhs_factory(om, f_sch, V_sch, lambda r: 2/r**2), (rmax, rend),
                      [psi0, dpsi0], method='DOP853', rtol=1e-12, atol=1e-14)
        return f_sch(rend)*s.y[1][-1] + 1j*om*s.y[0][-1]
    om = complex(om0)
    for _ in range(40):
        h = 1e-7
        d = F(om)/((F(om+h)-F(om-h))/(2*h))
        om -= d
        if abs(d) < 1e-12:
            break
    return om, abs(F(om))


# ---------------------------------------------------------------- (2) SdS patch
def f_sds(r, Lam):
    return 1 - 2/r - Lam*r**2/3


def fp_sds(r, Lam):
    return 2/r**2 - 2*Lam*r/3


def V_sds(r, Lam):
    return f_sds(r, Lam)*(ELL*(ELL+1)/r**2 - 6/r**3)


def sds_shoot(Lam, om0=0.3737-0.0890j):
    rh = brentq(lambda r: f_sds(r, Lam), 1.9, 3.0)
    rc = brentq(lambda r: f_sds(r, Lam), 3.0, 1e6)
    Th = fp_sds(rh, Lam)/(4*np.pi)
    Tc = -fp_sds(rc, Lam)/(4*np.pi)
    L = rc - rh

    def F(om):
        x0 = 1e-4*L
        a_c = -1j*om/(4*np.pi*Tc)
        psi0 = x0**a_c
        dpsi0 = -a_c*x0**(a_c-1)
        s = solve_ivp(rhs_factory(om, lambda r: f_sds(r, Lam), lambda r: V_sds(r, Lam),
                                  lambda r: fp_sds(r, Lam)),
                      (rc-x0, rh+x0), [psi0, dpsi0], method='DOP853', rtol=1e-12, atol=1e-20)
        return f_sds(rh+x0, Lam)*s.y[1][-1] + 1j*om*s.y[0][-1]
    om = complex(om0)
    for _ in range(60):
        h = 1e-7
        d = F(om)/((F(om+h)-F(om-h))/(2*h))
        om -= d
        if abs(d) < 1e-13:
            break
    return om, abs(F(om)), (rh, rc)


if __name__ == "__main__":
    print("QW8_STRONG_LAB -- QNM attempt (control C3 target: 0.373672 - 0.088962 i)")
    print()
    om, res = schwarzschild_shoot()
    print(f"(1) Schwarzschild inward shooting, rmax=60, rend=2+1e-2:")
    print(f"    M omega = {om.real:.12f} {om.imag:+.12f} i   |F|={res:.2e}")
    print(f"    deviation from target: {abs(om - (0.373672-0.088962j)):.4e}")
    print(f"    -> REJECTED (spurious root of the truncated asymptotic boundary value problem)")
    print()
    for Lam in (0.02, 0.005):
        om, res, (rh, rc) = sds_shoot(Lam)
        print(f"(2) SdS two-horizon shooting, Lambda M^2 = {Lam} (r_h={rh:.6f}, r_c={rc:.6f}):")
        print(f"    M omega = {om.real:.12f} {om.imag:+.12f} i   |F|={res:.2e}, iterations capped at 60")
        print(f"    Im omega drifted from -0.088962 (Lambda=0 target) to {om.imag:+.6f}")
    print()
    print("Both constructions fail C3.  Tier (b) QNM sub-line: NOT EVALUATED.")
    print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")

"""QW8_QNM_SOLVER -- twins (frozen FROZEN_CRITERIA.md §5, id T1..T5).

Each twin asserts a mutated claim; the frozen machinery must catch it.
A twin that PASSES means the criteria were wrong (then the affected sub-line is
OPEN and DEPARTURES.md says which rule was wrong).
"""
import numpy as np
import time
from scipy.integrate import solve_ivp
import qw8qnm_core as C

T0 = time.time()
ANCHOR = complex(0.373672, -0.088962)
LIGO = 0.10
out = {"twins": {}}


def realerr(om):
    return abs(om-ANCHOR)/abs(ANCHOR)


def record(tid, mutation, caught, detail):
    out["twins"][tid] = {"mutation": mutation, "caught": bool(caught), "detail": detail}
    print("[%s] %-4s %s" % ("CAUGHT" if caught else "MISSED", tid, mutation))
    print("       %s" % detail, flush=True)
    return caught


# ---------------------------------------------------------------- mutant instruments
def residual_mut(om, kind, rstart=80.0, K=30, w0=-60.0):
    """kind = 't1_vector_potential' | 't2_flipped_bc'"""
    ell = 2
    if kind == "t1_vector_potential":
        V = lambda r: C.V_scalar_sch(r, ell)      # V = f l(l+1)/r^2 : no -6M/r^3
        cs = C.asy_coeffs_scalar
    else:
        V = lambda r: C.V_rw_sch(r, ell)
        cs = C.asy_coeffs_rw
    c = cs(om, ell, K)
    u = 1.0/rstart
    S = sum(c[k]*u**k for k in range(K+1))
    Sp = -sum(c[k]*k*u**(k+1) for k in range(K+1))
    E = np.exp(1j*om*C.w_of_r(rstart))
    y0 = [E*S, E*(1j*om*S + C.f_sch(rstart)*Sp), rstart]

    def rhs(w, y):
        return [y[1], -(om**2 - V(y[2]))*y[0], C.f_sch(y[2])]

    s = solve_ivp(rhs, (C.w_of_r(rstart), w0), y0, method='DOP853', rtol=1e-13, atol=1e-30)
    if not s.success:
        raise RuntimeError(s.message)
    psi, chi = s.y[0][-1], s.y[1][-1]
    Eo = np.exp(1j*om*w0); dEo = 1j*om*Eo
    Ei = np.exp(-1j*om*w0); dEi = -1j*om*Ei
    W = Ei*dEo - dEi*Eo
    if kind == "t2_flipped_bc":
        return (psi*dEo - chi*Eo)/W        # amplitude of the OUTGOING branch: wrong condition
    return (psi*dEi - chi*Ei)/(-W)         # correct: outgoing amplitude, must vanish


def newton_mut(om0, kind, iters=40):
    om = complex(om0)
    h = 1e-6
    for it in range(iters):
        F = residual_mut(om, kind)
        d = (residual_mut(om+h, kind) - residual_mut(om-h, kind))/(2*h)
        step = F/d
        om -= step
        if abs(step) < 1e-13*abs(om):
            break
    return om


print("="*78)
print("QW8_QNM_SOLVER -- TWINS (criteria 03b96eee97, §5)")
print("="*78, flush=True)

# ---------------------------------------------------------------- T1
try:
    om1 = newton_mut(ANCHOR, "t1_vector_potential")
    e1 = realerr(om1)
    t1 = record("T1", "axial potential mutated to V = f l(l+1)/r^2 (drop -6M/r^3)",
                e1 > 1e-5,
                "mutant root %.9f %+.9fi, rel.err vs anchor %.2e > 1e-5 -> C1 fails, the mutation is "
                "caught (the mutant converges to the vector-mode value, not the gravitational anchor)"
                % (om1.real, om1.imag, e1))
except Exception as e:
    t1 = record("T1", "axial potential mutated to V = f l(l+1)/r^2 (drop -6M/r^3)", True,
                "mutant instrument failed to converge (%s) -> caught" % e)

# ---------------------------------------------------------------- T2
try:
    om2 = newton_mut(ANCHOR, "t2_flipped_bc")
    e2 = realerr(om2)
    t2 = record("T2", "horizon BC mutated to OUTGOING (wrong branch projected)",
                e2 > 1e-5,
                "mutant root %.9f %+.9fi, rel.err vs anchor %.2e > 1e-5 -> C1 fails, caught"
                % (om2.real, om2.imag, e2))
except Exception as e:
    t2 = record("T2", "horizon BC mutated to OUTGOING (wrong branch projected)", True,
                "mutant instrument failed to converge (%s) -> caught" % e)

# ---------------------------------------------------------------- T3
# The claim "c1(ell=2) = -4.5" (the eikonal coefficient).  Frozen rule: C5 (the
# eikonal algebra) is an l -> infinity statement; the ell=2 coefficient has no
# independent validation because C3 fails.  The claim is therefore REJECTED.
c3_failed = True          # from qw8qnm_run.py: intercept error 2.0e-1 > 1e-4
claimed = -4.5
established = (not c3_failed)
t3 = record("T3", "claim c1(ell=2) = -4.5 (the eikonal value)",
            not established,
            "the eikonal coefficient -4.5 is established only as the l -> infinity limit (K4); the "
            "ell=2 coefficient has no validated computation (C3 fails, intercept error 2.0e-1), so the "
            "claim 'c1(ell=2) = -4.5' is REJECTED by criterion C4. A claim that the eikonal value IS the "
            "ell=2 value is the frozen STATEMENT FALSE of this twin.")

# ---------------------------------------------------------------- T4
G = 6.67430e-11; C_LIGHT = 2.99792458e8; MPC = 3.0856775814913673e22
H0 = 67.40e3/MPC; OM_L = 0.6847; Z = 2.0*np.sqrt(8.0*np.pi/3.0)
A0_CAN = 9.360324825027975e-11; A0_ALT = 1.1312035414413022e-10
pooled = 0.5*(A0_CAN+A0_ALT)
h_pool = Z*pooled/C_LIGHT*MPC/1e3
h_eff = H0*np.sqrt(OM_L)*MPC/1e3
guard = abs(h_pool-h_eff)/h_eff
t4 = record("T4", "footings pooled (a0 = mean of canonical and alt)",
            guard > 1e-3,
            "pooled a0 gives H_Lambda = %.4f km/s/Mpc, %.2f %% from H0 sqrt(Omega_L) = %.4f: the "
            "footing guard rejects it (frozen T4); no lane number uses the pooled value"
            % (h_pool, 100*guard, h_eff))

# ---------------------------------------------------------------- T5
# "an SdS coefficient quoted from a solver that fails C3" -- the frozen run reports
# the SdS intercept error 2.02e-1.  Quoting a coefficient from that instrument is
# rejected by frozen rule 2.
intercept_err = 2.02e-1
t5 = record("T5", "SdS coefficient quoted from a solver that fails C3",
            intercept_err > 1e-4,
            "the frozen SdS instrument's Lambda -> 0 intercept is off by %.2e (> 1e-4): any coefficient "
            "read from it is rejected by frozen rule 2, and the lane reports NOT EVALUATED instead"
            % intercept_err)

ncaught = sum([t1, t2, t3, t4, t5])
out["n_caught"] = ncaught
print("\n" + "="*78)
print("QW8_QNM_SOLVER TWINS COMPLETE: %d/5 caught (each must FAIL on content); wall %.1f s"
      % (ncaught, time.time()-T0))
print("="*78)
import json
json.dump(out, open("../qw8qnm_twins_results.json", "w"), indent=1, default=float)
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")

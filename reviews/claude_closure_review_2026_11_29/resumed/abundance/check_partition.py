"""Run with Python 3, SciPy and SymPy. Outputs deterministic JSON to stdout."""
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import scipy
from scipy.integrate import quad, solve_ivp
from scipy.optimize import minimize_scalar
from scipy.special import expit, zeta
import sympy as sp


def exact_checks():
    Q, p, b, e, k, chi, lam = sp.symbols("Q p b e k chi lam", positive=True)
    lag = (Q-1)**2/(2*k) + e*(Q-lam)*b
    velocity = sp.solve(sp.diff(lag, Q)-p, Q)[0]
    free = (p*Q-lag).subs(Q, velocity) + b**2/(2*chi)
    expected = p + e*(lam-1)*b + k*(p-e*b)**2/2 + b**2/(2*chi)
    assert sp.simplify(free-expected) == 0
    relaxed = sp.solve(sp.diff(free, b), b)[0]
    assert sp.simplify(relaxed-e*chi*(k*p+1-lam)/(1+e**2*k*chi)) == 0
    assert sp.simplify(sp.diff(free, b, 2) - (1/chi+k*e**2)) == 0
    e_star = sp.sqrt(1/(k*chi))
    score = sp.factor(p / relaxed.subs(lam, 1))
    assert sp.simplify(score - 2*e_star - (e-e_star)**2/e) == 0
    # Direct Taylor expansion of the action of an advected unit of baryon charge.
    h, tau_t, tau_x, v, q = sp.symbols("h tau_t tau_x v q", real=True, positive=True)
    magnitude = sp.sqrt((q+h*tau_t)**2-(h*tau_x)**2)
    current_term = -(q+h*tau_t+h**2*tau_x*v)/magnitude
    assert sp.simplify(sp.diff(current_term,h,2).subs(h,0)/2 + tau_x**2/(2*q**2)+tau_x*v/q) == 0
    assert sp.simplify(sp.diff((magnitude-1)**2/(2*k), h,2).subs(h,0)/2
                       - tau_t**2/(2*k)+(q-1)*tau_x**2/(2*k*q)) == 0
    # Independent relaxation of two initial partitions through a varying response.
    def gamma(t):
        return 2.0 + t
    def alpha(t):
        return (1+t)/(1+(1+t)**2)
    def transfer(B0):
        return solve_ivp(lambda t, y: [-gamma(t)*(y[0]-alpha(t))], (0, 2), [B0],
                         rtol=1e-12, atol=1e-14).y[0, -1]
    expected_kernel = quad(lambda t: gamma(t)*alpha(t)*math.exp(-6+2*t+t*t/2),0,2)[0]
    assert abs(transfer(0)-expected_kernel) < 2e-12
    assert abs(transfer(1)-transfer(0)-math.exp(-6)) < 2e-12
    return {"exact_identities": 6, "washout_kernel_error": abs(transfer(0)-expected_kernel),
            "washout_memory_error": abs(transfer(1)-transfer(0)-math.exp(-6))}


PI = math.pi
ME = 0.51099895069e-3
MP = 0.93827208943
MPL = 1.220890e19
INV_MPC = 1.973269804e-16 / 3.0856775814913673e22
SPHOTON = PI**4 * (43/11) / (45*zeta(3))
YB = 5.931e-10 / SPHOTON
T_REF = 131.7
CHI_REF = 36/79*T_REF**2


def electron_plasma(T):
    """Ideal gas, zero electron chemical potential, instantaneous pre-annihilation nu decoupling."""
    x = ME/T
    def integrate(f):
        return quad(f, 0, 80, epsabs=1.e-13, epsrel=1.e-11)[0]
    def energy(y):
        return math.hypot(y,x)
    def fd(y):
        return expit(-energy(y))
    g = 4/(2*PI**2)
    rho_e = g*integrate(lambda y: y**2*energy(y)*fd(y))
    p_e = g/3*integrate(lambda y: y**4/energy(y)*fd(y))
    f = (6/PI**2)*integrate(lambda y: y**2*fd(y)*(1-fd(y)))
    rho_photon = PI**2/15
    s_em = 4*rho_photon/3 + rho_e + p_e
    Tnu_over_T = (s_em/(2*PI**2/45*5.5))**(1/3)
    rho_nu = PI**2/30*5.25*Tnu_over_T**4
    entropy = (s_em + 4*rho_nu/(3*Tnu_over_T))*T**3
    radiation = (rho_photon + rho_e + rho_nu)*T**4
    return f, entropy, radiation


def trial(mu_inv_mpc):
    k = 4*PI/(MPL*mu_inv_mpc*INV_MPC)**2
    mass_chi = 1/(k*CHI_REF)
    # Reference value used for sensitivity only, with m_b=m_p.
    tested_energy = 5.41*MP
    large = (tested_energy+math.sqrt(tested_energy**2-4*mass_chi))/2
    small = mass_chi/large
    ew_entropy = 2*PI**2/45*106.75*T_REF**3
    ew_rad = PI**2/30*106.75*T_REF**4
    ew_allowed = math.sqrt(2*.067*ew_rad/k)/(YB*ew_entropy)
    def stiff_for_residual(remaining_per_B, s, rho):
        return k*(YB*s*remaining_per_B)**2/(2*rho)
    def screened_stiff(T):
        # e(T) normalized to its value at T_REF. Relative double precision suffices over test interval.
        f, entropy, radiation = electron_plasma(T)
        f_ref = 1-3/(2*PI**2)*(ME/T_REF)**2
        residual = mass_chi/large + large*(1-f/f_ref)
        return stiff_for_residual(residual, entropy, radiation)
    log_grid = np.linspace(math.log(1e-5), math.log(0.02), 101)
    values = [screened_stiff(math.exp(x)) for x in log_grid]
    peak = int(np.argmax(values))
    assert 0 < peak < len(values)-1
    opt = minimize_scalar(lambda x: -screened_stiff(math.exp(x)),
                          method="bounded",bounds=(log_grid[peak-1], log_grid[peak+1]),
                          options={"xatol":1e-11})
    assert opt.success and 1-0.01 < max(values)/(-opt.fun) <= 1+1e-10
    ew_b = YB*ew_entropy
    q_hot = 1 + ew_b/(large*CHI_REF)
    scalar_num = q_hot*(q_hot-1)+k*large*ew_b
    hubble = math.sqrt(8*PI/3*ew_rad)/MPL
    mu = mu_inv_mpc*INV_MPC
    return {"EW_large_root_fixed_metric_phase_speed_sq_KQ_only":scalar_num/q_hot**2,
            "EW_large_root_fixed_metric_scalar_phase_speed_sq_with_same_clock_acceleration_at_10H":
                scalar_num/(q_hot**2+(10*hubble/mu)**2),
            "EW_large_root_k_chi_e_squared": large**2/mass_chi,
            "EW_small_root_k_chi_e_squared": small**2/mass_chi,
            "k_GeV_minus4": k,"R_min_sudden_release": 2*math.sqrt(mass_chi)/MP,
            "R_if_e_equals_electron_mass": (ME+mass_chi/ME)/MP,
            "R_if_e_equals_proton_mass": (MP+mass_chi/MP)/MP,
            "conditional_target_roots_GeV": [small,large],
            "max_clock_GeV_per_baryon_at_Tref_for_stiff_fraction_0p067": ew_allowed,
            "conditional_target_stiff_over_radiation_at_Tref_small_large": [
                stiff_for_residual(mass_chi/e,ew_entropy,ew_rad) for e in (small,large)],
            "conditional_target_large_branch_electron_response_peak_MeV": math.exp(opt.x)*1e3,
            "conditional_target_large_branch_electron_response_peak_stiff_fraction": -opt.fun,
            "peak_101_point_control": max(values)}


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[4]
    hashes = {}
    for path in ["closure_2026_11_10/R541D_baryon_current_cogenesis/gd_symbolic.py",
                 "closure_2026_11_10/R541D_baryon_current_cogenesis/gd_numbers.py",
                 "reviews/claude_closure_review_2026_11_29/ABUNDANCE_ORIGINS.txt",
                 "closure_2026_11_28/FLH1_field_law_cold_part_not_gathering/flh1_derive.py",
                 "closure_2026_11_28/AEK1_aether_kinetic_law_frame/aek1_derive.py",
                 str(Path(__file__).resolve().relative_to(root))]:
        hashes[path] = hashlib.sha256((root/path).read_bytes()).hexdigest()
    out = {"input_sha256":hashes,"library_versions":{"numpy":np.__version__,
           "scipy":scipy.__version__,"sympy":sp.__version__},"checks":exact_checks(),
           "BBN_baryon_yield":YB,"reference_geometric_inputs_are_not_measurements":True,
           "mu_K_inv_Mpc":{str(mu):trial(mu) for mu in (198.25,2.512e4,8.89e6)}}
    cold, hot = electron_plasma(0.00001), electron_plasma(.02)
    assert cold[0] < 1.e-16 and hot[0] > .9998
    print(json.dumps(out, indent=2, sort_keys=True))

"""Published DBI parameters at the RPS1 background and host diagnostics."""
from hashlib import sha256
import json
import math
from pathlib import Path
import sys

import numpy as np
import scipy
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[3]
EW = ROOT / "closure_2026_11_07/EW2_aest_nonlinear"
FIT = ROOT / "closure_2026_11_07/F1A_primary_cmb_audit/f1a.json"
CHECK = EW / "iter_2_web_cmb_kids/ew2_iter2.json"
KR1 = ROOT / "closure_2026_11_08/KR1_running_k_mass/kr1.json"
LENS = ROOT / "real_research/data/lensing_rar/brouwer2021_rar"
LENS_FILES = [LENS / f"Fig-9_RAR-KiDS-isolated_Massbin-{i}.txt" for i in range(1, 5)]
sys.path.insert(0, str(EW))
import ew2_lib as ew

C = 299792.458  # km/s
MU = 1 / 22.3  # per Mpc, published approximate length treated as its nominal value
LAMBDA_D = 1.0


def background(n, mu, lam):
    zeta = n / (2 * mu**2)
    r = math.sqrt(1 + lam * zeta**2)
    q = zeta / r
    cs2 = zeta / (r**2 * (r + zeta))
    m = mu * (1 + q) * r**1.5
    # (rho-rest)/rest, rationalized for small zeta
    excess = zeta / (1 + r)
    assert math.isclose(cs2, n * (1 + q) / (2 * m**2), rel_tol=2e-14)
    return excess, C * math.sqrt(cs2), m


def host_rows():
    bins = []
    for log_mass, path in zip((9.4, 10.45, 10.7, 10.9), LENS_FILES):
        table = np.loadtxt(path)
        retained = table[:, 1] / table[:, 4] > 0  # QX5 gobs has a positive prefactor
        mass = 10**log_mass * ew.MSUN
        radius = np.sqrt(ew.G * mass / table[retained, 0])
        bins.append((mass, radius))
    return bins


def host(a0, mu, lam, tol):
    shifts = []
    peak_q = 0.0
    drops = []
    for mass, radii in host_rows():
        baryons = ew.hernquist(mass)
        rm = math.sqrt(ew.G * mass / a0)
        vf2 = a0 * rm
        phi0 = ew.phi_c(baryons, mass, a0, mu, [0.0])[0]
        invlen = mu * rm / ew.MPC
        inner = math.log(1e-5 * ew.MPC / rm)
        outer = math.log(max(3.2 * ew.MPC, 1.05 * float(max(radii))) / rm)

        def rhs(log_r, y):
            x = math.exp(log_r)
            force = ew.g_aqual((baryons(x * rm) / mass + y[1]) / x**2, 1.0)
            q = -y[0] * vf2 / (C * 1000)**2
            # EW2 leading lapse q=-Phi/c^2, keeping the exact DBI shift charge.
            density_factor = 1 / math.sqrt(1 - lam * q**2)
            return (x * force, -invlen**2 * x**3 * y[0] * density_factor)

        sol = solve_ivp(rhs, (inner, outer), (phi0 / vf2, 0.0), method="DOP853",
                        rtol=tol, atol=tol / 100, dense_output=True, max_step=0.1)
        assert sol.success
        psi, extra = sol.sol(np.log(radii / rm))
        # The host calculation is weak field: Delta ln N = Delta Phi / c^2 at leading order.
        drops.append(float((psi[radii.argmax()] - psi[radii.argmin()]) * vf2 / 1e6))
        peak_q = max(peak_q, max(np.abs(sol.y[0])) * vf2 / (C*1000)**2)
        gravity = ew.g_aqual(ew.G * (baryons(radii) + mass * extra) / radii**2, a0)
        assert np.all(gravity > 0)
        law = ew.g_aqual(ew.G * baryons(radii) / radii**2, a0)
        shifts.extend(np.log10(law / gravity))
    return float(np.mean(shifts)), float(peak_q), len(shifts), drops


def main():
    fits = json.loads(FIT.read_text())
    control = json.loads(CHECK.read_text())
    family = json.loads(KR1.read_text())
    files = [Path(__file__).resolve(), FIT, CHECK, KR1, EW / "ew2_lib.py", *LENS_FILES]
    out = {"mu_Mpc_inverse": MU, "lambda_D": LAMBDA_D,
           "scipy": scipy.__version__, "numpy": np.__version__,
           "sha256": {str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in files},
           "footings": {}}
    a_bbn = 1 / (1 + 1e5 / (8.617333262e-5 * 2.7255))
    radiation = 3 * (100 / C)**2 * 2.47e-5 * (1 + 0.2271 * 3.046) / a_bbn**4
    for key, a0 in ew.A0.items():
        charge = 3 * (100 / C)**2 * fits[key]["best_B2"]["oc"]
        n_bbn = charge / a_bbn**3
        excess_bbn = background(n_bbn, MU, LAMBDA_D)[0] * n_bbn / radiation
        excess_cmb = background(charge * 1101**3, MU, LAMBDA_D)[0]
        quad_bbn = background(n_bbn, MU, 0.0)[0] * n_bbn / radiation
        _, speed, m2 = background(charge * 27, MU, LAMBDA_D)
        m0 = background(charge, MU, LAMBDA_D)[2]
        m_floor = math.sqrt(27 * charge / 2) * C / 13
        slope = math.log(m_floor / 0.063) / math.log(27)
        host_shift, peak_q, points, _ = host(a0, MU, LAMBDA_D, 1e-10)
        refined = host(a0, MU, LAMBDA_D, 1e-12)[0]
        weak = host(a0, MU, 0.0, 1e-12)[0]
        control_shift = host(a0, 10**-1.2, 0.0, 1e-11)[0]
        archived = control["foot"][key]["rows"]["0.0630957"]["host"]["G6"]
        assert abs(control_shift - archived) < 1e-4 and abs(host_shift - refined) < 1e-7
        assert excess_bbn < 0.067 < quad_bbn and abs(refined) < 0.05
        assert speed > 13 and excess_cmb > 1e-3
        d0 = family["footings"][key]["D0"]
        dmu, dlam = d0["mu"], d0["lam"]
        d0_bbn = background(n_bbn, dmu, dlam)[0] * n_bbn / radiation
        d0_cmb = background(charge * 1101**3, dmu, dlam)[0]
        _, d0_speed, _ = background(charge * 27, dmu, dlam)
        d0_host, d0_peak, d0_points, drops = host(a0, dmu, dlam, 1e-12)
        d0_host_coarse = host(a0, dmu, dlam, 1e-10)[0]
        assert math.isclose(d0_bbn, d0["B1b"]["X"], rel_tol=1e-12)
        assert abs(d0_host-d0_host_coarse) < 1e-7 and d0_peak < d0["q_max"]
        assert abs(d0_host) < .05 and d0_points == points and d0_speed < 13
        assert d0_cmb < .001 and not d0["GC"]["pass_"]
        zeta = charge / (2 * dmu**2)
        u = math.sqrt(dlam) * zeta
        r = math.hypot(1, u)
        q_out = zeta / r
        gap = d0["q_max"] / (r * (r + u))  # q_max - q_out
        allowed = C**2 * math.log1p(gap / (1 + q_out))
        assert all(drop > allowed for drop in drops)
        caps = []
        for drop in drops:
            max_q = d0["q_max"] + (1 + d0["q_max"]) * math.expm1(-drop / C**2)
            cap = 2 * dmu**2 * max_q / math.sqrt(1 - dlam * max_q**2)
            assert 0 < cap < charge
            caps.append(cap / charge)
        out["footings"][key] = {
            "fitted_charge_Mpc_minus2": charge, "BBN_excess_over_radiation": excess_bbn,
            "quadratic_BBN_same_mu": quad_bbn, "excess_over_rest_dust_z1100": excess_cmb,
            "z2_adiabatic_sound_kms": speed, "M_z2_Mpc_inverse": m2, "M_today_Mpc_inverse": m0,
            "z2_mass_floor_at_Q_at_least_one": m_floor,
            "minimum_today_DBI_mass_if_z2_adiabatic_gate": m_floor / 27**1.5,
            "required_mean_log_mass_slope_if_today_below_host_line": slope,
            "EW2_G6_dex": refined, "host_points": points, "max_abs_q_at_solver_nodes": peak_q,
            "host_tolerance_difference_dex": abs(refined-host_shift),
            "G6_minus_quadratic_same_mu_dex": refined-weak,
            "archived_quadratic_control_dex": archived, "recomputed_quadratic_control_dex": control_shift,
            "KR1_D0": {"mu_Mpc_inverse": dmu, "growth_calibrated_lambda_D": dlam,
                       "BBN_excess_over_radiation": d0_bbn, "excess_over_rest_dust_z1100": d0_cmb,
                       "z2_adiabatic_sound_kms": d0_speed, "EW2_G6_dex": d0_host,
                       "max_abs_q_at_solver_nodes": d0_peak, "q_at_DBI_pole": d0["q_max"],
                       "q_FLRW_today": q_out, "q_pole_minus_q_FLRW_today": gap,
                       "static_lapse_budget_c2_km2_s2_if_matched_today": allowed,
                       "EW2_host_potential_drops_km2_s2_in_bin_order": drops,
                       "max_static_outer_K_charge_over_mean_in_bin_order": caps,
                       "host_tolerance_difference_dex": abs(d0_host-d0_host_coarse),
                       "archive_capture_gate": d0["GC"]},
        }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()

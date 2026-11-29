"""Print the finite-acceleration, fixed-charge local kinetic audit as JSON."""
import ast
import hashlib
import json
import math
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parents[3]
AEK = ROOT / "closure_2026_11_28/AEK1_aether_kinetic_law_frame"
NUMBERS = AEK / "aek1_numbers.json"
INPUTS = AEK / "aek1_numbers.py"
AKD = ROOT / "closure_2026_11_10/AKD1_acceleration_keyed_dust/akd1_eval.json"
KD = ROOT / "closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json"


def lane_constants():
    wanted = {"G", "KPC", "A0", "LSTAR_PC", "MU_KIDS", "G_MIN"}
    result = {}
    for statement in ast.parse(INPUTS.read_text()).body:
        if isinstance(statement, ast.Assign) and len(statement.targets) == 1:
            name = getattr(statement.targets[0], "id", None)
            if name in wanted:
                result[name] = ast.literal_eval(statement.value)
    assert result.keys() == wanted
    return result


def symbolic_checks():
    r, q, b, t = sp.symbols("r q b t", positive=True)
    h, B = sp.Function("h")(r), sp.Function("B")(r)
    action = B + q**2 / (2*h)
    hessian = sp.hessian(action, (r, q))
    schur = hessian[0, 0] - hessian[0, 1]**2 / hessian[1, 1]
    fixed_n = {q**2: b*h**2}
    assert sp.simplify(schur.subs(fixed_n) - B.diff(r, 2) + b*h.diff(r, 2)/2) == 0
    transverse = action.diff(r)/r
    assert sp.simplify(transverse.subs(fixed_n) - B.diff(r)/r + b*h.diff(r)/(2*r)) == 0

    # t = |a|/R. S is constant outside the interval, and is C2 at each join.
    shape = 10*t**6 - 15*t**8 + 6*t**10
    ds = shape.diff(t)
    assert all(f.subs(t, 1) == value for f, value in [(shape, 1), (ds, 0), (ds.diff(t), 0)])
    assert sp.limit(ds/t, t, 0) == 0
    for function, expected in [(ds.diff(t), sp.Rational(80, 9)), (sp.cancel(ds/t), sp.Rational(15, 4))]:
        roots = sp.solve(function.diff(t), t)
        points = [0, 1] + [x for x in roots if x.is_real and 0 < x < 1]
        assert max(function.subs(t, point) for point in points) == expected

    # In the local law's simple-mu normalization the bare polarization
    # susceptibilities are 1/(1+r/a0) transversely and its square radially.
    # The spatial stiffness adds a rank-one inverse-susceptibility term.
    T, L, X = sp.symbols("T L X", positive=True)
    inverse = sp.diag(1/L, 1/T, 1/T)  # background acceleration along x
    e = sp.Matrix([0, 1, 0])
    for wave, expected in [(e, T/(1 + X*T/2)), (sp.Matrix([1, 0, 0]), T)]:
        inverse_stiff = inverse + X*wave*wave.T/2
        assert sp.simplify((e.T*inverse_stiff.inv()*e)[0] - expected) == 0
    return {
        "clock_schur_radial_residual": 0,
        "transverse_eigenvalue_residual": 0,
        "max_shape_radial_curvature": "80/9",
        "max_shape_transverse_curvature": "15/4",
        "both_rank_one_projection_residuals": 0,
    }


def evaluate(footing, constants, recorded, clock, cosmology):
    smooth = recorded["Q4i_smooth"][footing]
    flat = recorded["Q4i_flat"][footing]
    radius = smooth["g_min_KiDS"]["g_c"]  # acceleration R, in m/s²
    a0 = 1000 * smooth["1e-3_a0"]["g_c"]
    assert math.isclose(radius, constants["G_MIN"][footing], rel_tol=1e-13)
    assert math.isclose(a0, constants["A0"][footing], rel_tol=1e-13)
    mu_lo = constants["MU_KIDS"][footing]
    mu_hi = clock["A2"][footing]["mu_eff"]
    scale_pc = constants["LSTAR_PC"][footing]

    # omega_d is Omega_d h². Both rho and this W scale are inputs of the
    # old AEK1 numerical model; neither measures density at a galaxy front.
    mpc_m = 1000 * constants["KPC"]
    G = constants["G"]
    omega_d = cosmology[footing]["setting"]["omega_d"]
    rho = omega_d * 3 * (100_000/mpc_m)**2 / (8*math.pi*G)
    assert math.isclose(rho, flat["rho_d0"], rel_tol=1e-13)
    weight_lo = (4*math.pi*G*rho / ((mu_lo/mpc_m)*radius))**2
    assert math.isclose(weight_lo, flat["W_min_z0"], rel_tol=1e-13)
    W = weight_lo*(1 - (mu_lo/mu_hi)**2)
    u = radius/a0
    cap = 2*(u-math.log1p(u))/u**2
    radial_lower = (1+u)**-2 - (40/9)*W
    transverse_lower = (1+u)**-1 - (15/8)*W
    assert min(radial_lower, transverse_lower) > 0

    # At t=1/sqrt(2) the reciprocal-stiffness shape reaches its maximum
    # transverse penalty. Only the absolute orientations stated here apply.
    T = 1/(1+u/math.sqrt(2))
    penalty = 15*W/8
    kL = math.sqrt(2*(1/penalty - 1/T))
    projected = T/(1+kL**2*T/2) - penalty
    assert abs(projected) < 1e-13
    assert T/(1+(2*kL)**2*T/2) - penalty < 0 < T - penalty
    return {
        "a0_m_per_s2": a0, "R_m_per_s2": radius, "mu_lo_per_Mpc": mu_lo,
        "mu_hi_per_Mpc": mu_hi, "Lstar_pc": scale_pc,
        "input_mean_density_kg_per_m3": rho,
        "W0_from_AEK1_infinite_mu_hi": flat["W_min_z0"], "W0_finite_endpoint": W,
        "sharp_unscreened_constant_density_capacity_W": cap,
        "supremum_z_for_any_flat_origin_shape_at_stipulated_mean_density": (cap/W)**(1/6)-1,
        "z0_witness_lower_bound_parallel": radial_lower,
        "z0_witness_lower_bound_each_perpendicular": transverse_lower,
        "z_where_sufficient_radial_witness_bound_reaches_zero": ((9/40)/(W*(1+u)**2))**(1/6)-1,
        "conditionally_screened_midpoint": {
            "r_over_R": 1/math.sqrt(2), "bare_law_perpendicular": T,
            "key_subtraction": penalty, "crossing_kLstar_if_k_parallel_to_tilt": kL,
            "crossing_wavelength_pc_if_k_parallel_to_tilt": 2*math.pi*scale_pc/kL,
            "residual_at_crossing": projected,
            "coefficient_at_twice_crossing_k": T/(1+(2*kL)**2*T/2) - penalty,
            "coefficient_if_k_perpendicular_to_tilt_along_background_acceleration": T-penalty,
        },
    }


def main():
    c = lane_constants()
    recorded, clock, cosmo = [json.loads(path.read_text()) for path in (NUMBERS, AKD, KD)]
    assert recorded["mutate"] is False
    report = {
        "status": "Post-hoc analytic audit of a hypothetical local block; changes no lane grade.",
        "input_sha256": {
            str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in (NUMBERS, INPUTS, AEK / "aek1_derive.py", AKD, KD)
        },
        "scope": [
            "Coincident local rest frames; algebraic unscreened polarization, bare c14=0, positive EH normalization. The clock velocity is independent; lapse, shift and the other fields have not been constrained here.",
            "The first calculation varies acceleration through 0 to R while holding local proper charge fixed at the z=0 cosmological model mean. This is a family of trial local states. Its density and acceleration history were not measured in any halo.",
            "In natural units K times the local action is B(r)+q²/(2h(r)), h=1/M(r²), q=Q-1 and (K n)²=q²/h². Derivatives of h and B are with respect to r=|a|. B=a0²[r/a0-log(1+r/a0)].",
            "The independent-clock Schur complement equals the radial and transverse components of Hess[B-(K n)² h/2], holding n fixed only during this local differentiation. At constant n the strict capacity is (K n)² delta_h < 2[B(R)-B(0)].",
            "The witness uses h=h0+delta_h*(10s³-15s⁴+6s⁵), s=(r/R)², with constant extension. The reported rigorous lower bounds on the Hessian account for every acceleration in the interval. These select one shape, not a derived stiffness.",
            "For numerical scaling W=(4pi G rho)²*(mu_lo^-2-mu_hi^-2)/R² in SI with mu in inverse metres, per AEK1's matter-density to proper-charge convention. W grows as (1+z)^6 only if that mean-density prescription is imposed.",
            "Finite-k numbers apply separately if AEK1's spatial-gradient coefficient is active and its local rank-one polarization reduction applies. The receiving tilt is perpendicular to the background acceleration. k parallel to the tilt screens that polarization; k perpendicular to it along the background acceleration leaves it unscreened. At k parallel to the tilt this is longitudinal to the wavevector; it is not a proven physical vector ghost.",
            "No joint local background with the nominated density, acceleration and screening was solved. Gravity, additional background derivative couplings, lapse, shift, hyperbolicity and ultraviolet completion remain untested. The positive unscreened example and negative projected coefficient are each scoped results.",
        ],
        "symbolic_checks": symbolic_checks(),
        "footings": {f: evaluate(f, c, recorded, clock, cosmo["footings"]) for f in ("canonical", "alt")},
    }
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()

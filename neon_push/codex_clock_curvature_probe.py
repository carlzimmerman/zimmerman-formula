"""Verify the static and frozen scalar claims in CODEX_CLOCK_CURVATURE_2026_12_08.md."""

import math

import sympy as sp


def check_constraint_elimination():
    v, shift, zeta, lapse, source = sp.symbols("v shift zeta lapse source")
    lam, gamma, alpha, d = sp.symbols("lambda gamma alpha d")
    velocity = -6 * v**2 - 4 * v * shift - lam * (3 * v + shift)**2 - gamma * shift**2
    spatial = 2 * zeta**2 + 4 * lapse * zeta + alpha * lapse**2 + d * (zeta + lapse)**2
    shift_solution = sp.solve(sp.diff(velocity, shift), shift)[0]
    lapse_solution = sp.solve(sp.diff(spatial, lapse), lapse)[0]
    kinetic = sp.factor(velocity.subs(shift, shift_solution) / v**2)
    stiffness = sp.factor(-spatial.subs(lapse, lapse_solution) / zeta**2)

    assert sp.simplify(kinetic - (2 + 3 * lam) * (2 - 3 * gamma) / (lam + gamma)) == 0
    assert sp.simplify(stiffness - (2 - alpha) * (2 + d) / (alpha + d)) == 0
    speed_squared = sp.factor((stiffness / kinetic).subs(d, 3 * lam))
    assert sp.simplify(speed_squared.subs({alpha: 0, gamma: 0}) - sp.Rational(1, 3)) == 0
    static = spatial - 2 * source * lapse
    response = sp.solve([sp.diff(static, zeta), sp.diff(static, lapse)], [zeta, lapse])
    assert sp.simplify(response[lapse] - source / (alpha - 2)) == 0
    assert sp.simplify(response[zeta] + response[lapse]) == 0
    print("Symbolic shift and lapse elimination, static response, and filter-free wave: verified")


def check_rational_poles():
    """At zero charge, the spatially filtered dispersion has genuine complex poles."""
    x_sq = sp.Symbol("x_sq")
    weight = sp.Rational(1, 3)
    lam = 256 * x_sq**2
    inverse_filter_squared = (1 + x_sq / 24) ** 24
    numerator = x_sq * lam * inverse_filter_squared
    denominator = 3 * lam * inverse_filter_squared + weight * (2 + 3 * lam)
    assert sp.degree(denominator, x_sq) == 26
    assert sp.degree(sp.gcd(numerator, denominator), x_sq) == 0
    print("Rational spatial filter diagnostic: dispersion has uncancelled poles")


def gaussian_mode(x, weight, dimensionless_charge):
    lam = (4 * x) ** 4
    gamma = 2 * dimensionless_charge / x**2
    p = weight * math.exp(-x**2)
    alpha = 2 * p / (1 + p)
    h = 1 - 1.5 * gamma
    denominator = 2 * p + 3 * lam * (1 + p)
    speed_squared = (lam + gamma) / (h * denominator)
    kinetic = (2 + 3 * lam) * (2 - 3 * gamma) / (lam + gamma)
    assert 0 <= alpha < 2 and kinetic > 0 and 0 < speed_squared
    assert speed_squared <= 1 / 3 or math.isclose(speed_squared, 1 / 3, rel_tol=1e-14)

    # Analytic derivative d log(omega/k)^2 / d log(k).
    denominator_slope = (-2 * x**2 * p * (2 + 3 * lam) + 12 * lam * (1 + p)) / denominator
    slope = (4 * lam - 2 * gamma) / (lam + gamma) - 3 * gamma / h - denominator_slope
    return math.sqrt(speed_squared) * (1 + slope / 2)


def scan_solar_band():
    light_speed = 299_792_458
    au = 149_597_870_700
    ell = 6_978 * au
    cases = {
        "canonical": (2.59e-28, 1.0929),
        "alt": (2.92e-28, 1.1106),
    }
    for name, (negative_charge, unfiltered_myr) in cases.items():
        tau = unfiltered_myr * 1e6 * 365.25 * 86_400
        weight = negative_charge * tau**2
        scaled_charge = -negative_charge * (ell / light_speed) ** 2
        x_min = 1 / 12
        x_cut = (2 * abs(scaled_charge) / 4**4) ** (1 / 6)
        k_samples = (x_min * (100 / x_min) ** (i / 12_000) for i in range(12_001))
        peak_group = max(abs(gaussian_mode(x, weight, scaled_charge)) for x in k_samples)
        assert x_cut < x_min and peak_group < 1
        print(f"{name}: w={weight:.6f}, k_cut*ell={x_cut:.6g}, "
              f"minimum sampled k*ell={x_min:.6g}, peak radial group/c={peak_group:.6f}")


if __name__ == "__main__":
    check_constraint_elimination()
    check_rational_poles()
    scan_solar_band()

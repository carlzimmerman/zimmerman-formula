"""Check the symbolic identities for the regular vacuum clock and its scalar reduction."""

import json
from pathlib import Path
import sys

import sympy as sp


def de_sitter_residuals():
    t, r, theta, phi = sp.symbols("t r theta phi", real=True)
    hubble = sp.symbols("H", positive=True)
    coords = (t, r, theta, phi)
    a_sq = sp.exp(2 * hubble * t)
    metric = sp.diag(-1, a_sq, a_sq * r**2, a_sq * r**2 * sp.sin(theta)**2)
    inverse = metric.inv()
    connection = {}
    for i in range(4):
        for j in range(4):
            for k in range(4):
                entry = sum(
                    inverse[i, l] * (sp.diff(metric[l, k], coords[j])
                                     + sp.diff(metric[l, j], coords[k])
                                     - sp.diff(metric[j, k], coords[l]))
                    for l in range(4)
                ) / 2
                connection[i, j, k] = sp.simplify(entry)
    ricci = sp.zeros(4)
    for j in range(4):
        for k in range(4):
            ricci[j, k] = sp.simplify(sum(
                sp.diff(connection[i, j, k], coords[i])
                - sp.diff(connection[i, i, j], coords[k])
                + sum(connection[i, i, l] * connection[l, j, k]
                      - connection[i, k, l] * connection[l, i, j] for l in range(4))
                for i in range(4)
            ))
    curvature = (inverse * ricci).trace().simplify()
    vacuum = (ricci + (3 * hubble**2 - curvature / 2) * metric).applyfunc(sp.simplify)
    assert vacuum == sp.zeros(4)
    assert sp.simplify(curvature - 12 * hubble**2) == 0
    return str(curvature)


def check():
    curvature = de_sitter_residuals()
    k, a0, s, a, x, h, delta, q = sp.symbols("K a0 s a x H delta q", positive=True)
    p = sp.symbols("p", real=True)
    w = a0**2 / k * (-k * s / a0 - sp.log(1 - k * s / a0))
    assert sp.simplify(sp.diff(w, s) / s - k / (1 - k * s / a0)) == 0
    assert sp.simplify(sp.diff(w, s, 2) - k / (1 - k * s / a0)**2) == 0
    gamma = sp.sqrt(1 + (p / a)**2)
    assert sp.simplify(gamma**2 - (p / a)**2 - 1) == 0
    assert sp.simplify(sp.diff(gamma, p, 2) - a**-2 / gamma**3) == 0
    penalty = x**2 * sp.exp(-1 / x)
    assert sp.simplify(sp.diff(penalty, x, 2) - sp.exp(-1/x) * (2 + 2/x + 1/x**2)) == 0

    # At r=r0, p=0, p_r=1/Int_t^0 a^-2. Compute the expansion from the
    # spherical divergence including the radial area factor a^3 r^2.
    t, r, r0 = sp.symbols("t r r0", real=True)
    label = sp.Function("p")(t, r)
    scale = sp.exp(h * t)
    n_time = sp.sqrt(1 + (label / scale)**2)
    n_radial = -label / scale**2
    volume = scale**3 * r**2
    divergence = (sp.diff(volume * n_time, t) + sp.diff(volume * n_radial, r)) / volume
    integral = sp.integrate(sp.exp(-2 * h * x), (x, t, 0))
    on_center = divergence.subs({label: 0, sp.diff(label, t): 0,
                                 sp.diff(label, r): 1 / integral}, simultaneous=True)
    on_center = sp.simplify(on_center.subs(r, r0))
    residue = sp.limit(delta * on_center.subs(t, -delta), delta, 0, dir="+")
    assert residue == -1
    upper_test = gamma.subs(p, q) - gamma.subs(p, 0)
    assert sp.simplify(upper_test - (q/a)**2 / (sp.sqrt(1 + (q/a)**2) + 1)) == 0
    assert upper_test.subs({a: 1, q: sp.Rational(4, 3)}) == sp.Rational(2, 3)
    # Flipping the spatial sign in the unit-norm equation must break it.
    norm_wrong = (gamma**2 + (p/a)**2 - 1).subs({a: 1, p: sp.Rational(3, 4)})
    assert norm_wrong == sp.Rational(9, 8)
    return {"einstein_plus_lambda_residual": "zero 4 by 4 matrix",
            "spacetime_scalar_curvature": curvature, "focus_residue": str(residue),
            "eikonal_residual": "0", "convex_penalty_second_derivative_checked": True,
            "constitutive_hessian_eigenvalues_checked": True,
            "expanding_corner_viscosity_residual_at_a1_q4over3": "2/3",
            "wrong_metric_sign_residual_at_a1_p3over4": str(norm_wrong)}


if __name__ == "__main__":
    Path(sys.argv[1]).write_text(json.dumps(check(), indent=2) + "\n")

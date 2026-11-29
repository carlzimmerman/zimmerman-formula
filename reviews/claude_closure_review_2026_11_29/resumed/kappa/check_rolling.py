"""Exact checks for the two-future-horizon rolling response. Run with SymPy."""
import json
import sympy as sp


def run():
    r, tau = sp.symbols("r tau", real=True)
    rb, rc = sp.Integer(1), sp.Integer(3)
    f = (r - rb) * (rc - r) * (r + 4) / (13 * r)
    tilt = 2 - r
    weight = sp.cancel((1 - tilt**2) / f)
    assert weight == 13 * r / (r + 4)
    inverse = sp.Matrix([[-weight, tilt], [tilt, f]])
    assert sp.cancel(inverse.det()) == -1
    A = rb**2 + rc**2
    volume = (rc**3 - rb**3) / 3
    slope = 4 * (sp.diff(f, r).subs(r, rb) - sp.diff(f, r).subs(r, rc)) / volume
    assert slope == sp.Rational(88, 169)
    profile = (r - rb)**2 * (rc - r)**2
    source_weight = r**2 * profile**3 / (24 * sp.pi)
    primitive = sp.integrate(source_weight, r)
    moment = primitive.subs(r, rc) - primitive.subs(r, rb)
    drift = sp.factor(slope * moment / A)  # factors epsilon^3/kappa removed
    flux = rb**2 * drift - slope * (primitive - primitive.subs(r, rb))
    grad = sp.cancel((flux - r**2 * tilt * drift) / (r**2 * f))
    edges = [sp.factor(grad.subs(r, h)) for h in (rb, rc)]
    assert all(v.is_finite for v in edges)
    assert sp.cancel(grad / drift).as_numer_denom()[1].subs(r, 2) != 0
    assert sp.simplify(flux.subs(r, rb) - rb**2 * drift) == 0
    assert sp.simplify(flux.subs(r, rc) + rc**2 * drift) == 0
    assert sp.cancel(sp.diff(r**2 * (tilt * drift + f * grad), r) + slope * source_weight) == 0

    # Local conservation law for a time-dependent test function with independent
    # radial and time derivatives. The left side is the transformed wave operator.
    phi = sp.Function("phi")(tau, r)
    u_tau, u_r = sp.diff(phi, tau), sp.diff(phi, r)
    momentum = r**2 * (weight * u_tau - tilt * u_r)
    radial_flux = r**2 * (tilt * u_tau + f * u_r)
    transformed = (sp.diff(r**2 * f * (u_r + tilt / f * u_tau), r)
                   + tilt / f * sp.diff(r**2 * f * (u_r + tilt / f * u_tau), tau)
                   - r**2 / f * sp.diff(phi, tau, 2))
    assert sp.simplify(transformed + sp.diff(momentum, tau) - sp.diff(radial_flux, r)) == 0
    start_inner, start_outer = sp.Rational(3, 2), sp.Rational(5, 2)
    b_delay = sp.integrate(sp.apart((1 - tilt) / f, r), (r, rb, start_inner))
    c_delay = sp.integrate(sp.apart((1 + tilt) / f, r), (r, start_outer, rc))
    assert float(b_delay) > 0 and float(c_delay) > 0

    y = sp.symbols("y", positive=True)
    d = 1 + y + y**2  # use rc=1; L^2=d
    slope_diff = (1 - 3*y**2/d)/y - (1 - 3/d)
    gb_ratio = (1-y)*sp.sqrt(d)*(d+3*y)/(2*y*(1+y**2))
    assert sp.simplify((4*slope_diff/(1+y**2))/(8/d**sp.Rational(3,2))-gb_ratio) == 0
    assert sp.expand(d+3*y-(1+4*y)) == y**2
    # q_dS is checked in both the planar and the static charts.
    L, alpha, lam = sp.symbols("L alpha lambda", positive=True)
    q_ds = 8*alpha/L**3 - lam*L/3
    f_ds = 1-r**2/L**2
    time_shift = L/2*sp.log(f_ds)
    assert sp.simplify(sp.diff(r**2*f_ds*q_ds*sp.diff(time_shift,r),r)/r**2
                       - (lam-24*alpha/L**4)) == 0
    assert sp.simplify(3/L*q_ds - (24*alpha/L**4-lam)) == 0
    q_external = sp.simplify(q_ds.subs({L:sp.sqrt(13), alpha:1, lam:slope}))
    assert sp.simplify(q_external + 64/(39*sp.sqrt(13))) == 0
    return dict(status="all checks passed", source_units="rb=1, rc=3, alpha=1",
                slope=str(slope), regular_time_weight=str(weight),
                cubic_drift_per_epsilon3_over_kappa=str(drift),
                regular_radial_derivative_per_epsilon3_over_kappa_at_b_c=list(map(str, edges)),
                first_signal_times_for_interior_support=[float(b_delay),float(c_delay)],
                homogeneous_de_Sitter_attractor=str(q_external),
                minimum_momentum_increase_per_time_if_both_match=str(-A*q_external),
                round_trip_flat_patch_to_half_L_over_L=float(sp.log(3)))


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))

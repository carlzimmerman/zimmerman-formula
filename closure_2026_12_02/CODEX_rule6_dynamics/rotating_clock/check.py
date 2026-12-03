"""Check the circular geometry identities and the compact-current example."""
from math import isclose

import sympy as sp


def geometry_check():
    r = sp.symbols("r", positive=True)
    lapse, drag = (sp.Function(name)(r) for name in ("L", "omega"))
    v, a, b = sp.symbols("v a b", real=True)
    metric = sp.Matrix([[-lapse**2 + r**2 * drag**2, -r**2 * drag],
                        [-r**2 * drag, r**2]])
    omega = drag + lapse * v / r
    tangent = sp.Matrix([1, omega])
    geodesic = (tangent.T * metric.diff(r) * tangent)[0] * r / (2 * lapse**2)
    expected = v**2 - r**2 * drag.diff(r) * v / lapse - r * lapse.diff(r) / lapse
    assert sp.simplify(geodesic - expected) == 0
    clock = sp.Matrix([a, b])
    norm = -(clock.T * metric.inv() * clock)[0]
    assert sp.simplify(norm - (a + drag * b)**2 / lapse**2 + b**2 / r**2) == 0

    e, d = sp.symbols("e d", real=True)
    rapidity = sp.symbols("rapidity", real=True)
    boost = sp.Matrix([[sp.cosh(rapidity), sp.sinh(rapidity)],
                       [sp.sinh(rapidity), sp.cosh(rapidity)]])
    stress = sp.diag(e, -e)
    assert (boost.T * stress * boost - stress).applyfunc(sp.trigsimp) == sp.zeros(2)
    wrong = sp.diag(e, -e + d)
    assert sp.simplify((boost.T * wrong * boost)[0, 1]) != 0

    # Derive the axial constraint's radial coefficients directly from the spatial metric.
    theta = sp.symbols("theta", positive=True)
    radial_metric = sp.Function("B")(r)
    root_h = radial_metric * r**2 * sp.sin(theta)
    circumference_radius = r * sp.sin(theta)
    flux_weight = root_h * circumference_radius**2 / (lapse * radial_metric**2)
    source_weight = root_h * circumference_radius**2 / lapse
    assert sp.simplify(flux_weight / sp.sin(theta)**3 - r**4 / (lapse * radial_metric)) == 0
    assert sp.simplify(source_weight / sp.sin(theta)**3 - r**4 * radial_metric / lapse) == 0
    assert sp.integrate(sp.sin(theta)**3, (theta, 0, sp.pi)) == sp.Rational(4, 3)

    x = sp.symbols("x", positive=True)
    potential = -x - sp.log(1 - x)
    splitting = x**2 / (1 - x)
    assert sp.simplify(sp.diff(splitting - 2 * potential, x) - x**2 / (1 - x)**2) == 0


def source_check():
    g, c = 6.67430e-11, 299792458.0
    solar_mass, kpc = 1.98847e30, 3.085677581491367e19
    a, r = 5 * kpc, 30 * kpc
    scale = 4 * g * 1e11 * solar_mass * 200000 / c**2
    speed = scale * (1 / (r - a) - 1 / r)
    shear = speed + scale * r * ((r - a)**-2 - r**-2)
    assert isclose(speed, 0.025522989610940676, rel_tol=1e-12)
    assert isclose(shear, 0.08167356675501017, rel_tol=1e-12)
    print(f"R|omega| <= {speed:.9f} m/s")
    print(f"|R^2 omega'| <= {shear:.9f} m/s")
    print(f"First-order orbital-speed shift <= {shear / 2:.9f} m/s")


if __name__ == "__main__":
    geometry_check()
    source_check()

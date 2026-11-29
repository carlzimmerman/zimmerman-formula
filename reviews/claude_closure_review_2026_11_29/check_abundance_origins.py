"""Exact local algebra for ABUNDANCE_ORIGINS.txt. Requires Python 3 and SymPy."""

from fractions import Fraction

import sympy as sp


def verify_clock_and_plasma():
    n, chi, stiffness = sp.symbols("n chi stiffness", positive=True)
    eps, baryons = sp.symbols("eps baryons", real=True)
    rho = n + stiffness * n**2 / 2
    pressure = stiffness * n**2 / 2
    assert sp.simplify(sp.diff(rho, n) / (rho + pressure) - 1/n) == 0
    free_energy = rho.subs(n, -eps*baryons) + baryons**2 / (2*chi)
    curvature = sp.diff(free_energy, baryons, 2)
    assert curvature.is_positive
    optimum = sp.solve(sp.diff(free_energy, baryons), baryons)[0]
    assert sp.simplify(optimum - eps/curvature) == 0
    clock_charge = -eps*optimum
    clock_rate = 1 + stiffness*clock_charge
    assert sp.simplify(clock_charge + eps**2/curvature) == 0
    assert sp.simplify(clock_rate - 1/(chi*curvature)) == 0
    assert sp.simplify(optimum - chi*eps*clock_rate) == 0
    print("Clock continuity and the coupled neutral equilibrium identities verified.")


def verify_flavor_response():
    eps, c, f, hi, hj, eta = sp.symbols("eps c f hi hj eta")
    transfer = sp.Matrix([[-eps, -eps], [c+f*hi**2, c+f*hj**2]])
    response = transfer * sp.Matrix([eta, -eta])
    assert response[0] == 0
    assert sp.simplify(response[1] - eta*f*(hi**2-hj**2)) == 0
    assert sp.factor(transfer.det() - eps*f*(hi**2-hj**2)) == 0
    assert transfer.subs(f, 0).det() == 0
    correction = Fraction("0.3328") / Fraction(28, 79)
    canonical, alternate = (float(correction * Fraction(v))
                            for v in ("-1.79695", "-1.79761"))
    print("Compensated flavor response and zero-flavor control verified.")
    print(f"Flavor-blind illustrative conversion ×{float(correction):.9f}.")
    print(f"Required couplings {canonical:.6f}, {alternate:.6f} GeV.")


if __name__ == "__main__":
    verify_clock_and_plasma()
    verify_flavor_response()

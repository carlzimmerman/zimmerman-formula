"""Symbolic cross-checks for KAPPA_ORIGINS.txt (Python 3 and SymPy)."""

import sympy as s


def main():
    g, h, a, eta, t, x = s.symbols("g h a eta t x", positive=True)
    root = s.sqrt(g**2 + h**2)
    excess = g**2 / (root + h)
    assert s.simplify(excess - (root - h)) == 0
    assert s.limit(excess / g**2, g, 0) == 1 / (2*h)
    assert s.limit(g - excess, g, s.oo) == h
    # Exact remainder implies the stated uniform bound for h >= h_min.
    remainder = g**4 / (2*h*(root+h)**2)
    assert s.simplify(g**2/(2*h) - excess - remainder) == 0
    simple = g**2 / (g+a)
    assert s.limit(simple / g**2, g, 0) == 1/a
    assert s.limit(g - simple, g, s.oo) == a
    assert s.limit((simple - g**2/a)/g**3, g, 0) == -1/a**2

    # t = sqrt(u) avoids a formal series at a negative thermal excess.
    accel = t * s.sqrt(2+t**2)
    response = accel**2 / (accel+eta)
    series = s.series(response, t, 0, 4).removeO()
    assert s.simplify(series - 2*t**2/eta + 2*s.sqrt(2)*t**3/eta**2) == 0

    area = x - s.log(1+x)
    assert s.simplify(s.diff(area, x) - x/(1+x)) == 0
    assert area.subs(x, 0) == 0
    assert s.limit(area, x, s.oo) == s.oo
    threshold = s.nsolve(area - 16*s.pi, 54)
    assert abs(float(area.subs(x, threshold) - 16*s.pi)) < 1e-13

    density_factor = s.sqrt(8*s.pi/3)
    print(f"Geometric mean / cH = {float(1/s.sqrt(2*density_factor)):.8f}")
    print(f"Target / cH = {float(1/(2*density_factor)):.8f}")
    print(f"Required thermal susceptibility = {float(4*density_factor):.8f}")
    print(f"Finite-window bound at zero upper vacuum term = {threshold:.8f}")
    print("All symbolic identities passed.")


if __name__ == "__main__":
    main()

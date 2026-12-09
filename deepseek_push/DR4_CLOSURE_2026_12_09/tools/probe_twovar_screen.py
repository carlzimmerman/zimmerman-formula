#!/usr/bin/env python3
"""Two-variable screen, band-level linear-programming probe. NOT A GRADE.

The record names one open door: a smooth two-variable screen (JGS1: "Open door named, not
graded: a smooth two-variable screen"; ALT1: "screens that switch on two variables ... not
excluded here"). This probe asks the cheapest version of the question:

  is there a low-degree polynomial S(x, y) with S <= 0.02 on the screen classes and
  S >= 0.98 on the boost classes, and 0 <= S <= 1 on the whole domain?

with x = log10(size / m) and y = log10(T / s^-2) from ALT1's table. The bands are RECTANGLES,
which overstates the domain (a real system's size and tide are correlated), so an infeasible
answer here is NOT a grade of the door. It only says the rectangle relaxation is too strong
for a low-degree polynomial: the real test needs per-object points (TVS1's criteria).

Run: python3 probe_twovar_screen.py -> probe_twovar_screen.out
"""
import numpy as np
from scipy.optimize import linprog

CLASSES = {
    "SS":     ((10.76, 12.16), (-16.05, -11.86), 0.0),
    "WB":     ((14.48, 15.65), (-26.83, -22.61), 1.0),
    "Pal4":   ((17.61, 17.69), (-28.60, -27.78), 0.0),
    "dwarfs": ((18.57, 19.81), (-31.81, -29.03), 1.0),
    "SPARC":  ((19.52, 21.52), (-32.90, -29.83), 1.0),
}
XS = (10.0, 22.5)
YS = (-34.0, -11.0)
OUT = []


def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.append(s)
    print(s, flush=True)


def basis(x, y, d):
    return [x ** i * y ** j for i in range(d + 1) for j in range(d + 1 - i)]


def scaled(x, y):
    return ((x - XS[0]) / (XS[1] - XS[0]) * 2 - 1,
            (y - YS[0]) / (YS[1] - YS[0]) * 2 - 1)


def feasible_2d(d, lo=0.02, hi=0.98, n_band=12, n_grid=60):
    pts = []
    for (x0, x1), (y0, y1), val in CLASSES.values():
        for x in np.linspace(x0, x1, n_band):
            for y in np.linspace(y0, y1, n_band):
                pts.append((x, y, val))
    n = len(basis(0, 0, d))
    A, b = [], []
    for x, y, val in pts:
        xs, ys = scaled(x, y)
        r = np.array(basis(xs, ys, d))
        if val == 0.0:
            A.append(r); b.append(lo)
        else:
            A.append(-r); b.append(-hi)
    for x in np.linspace(XS[0], XS[1], n_grid):
        for y in np.linspace(YS[0], YS[1], n_grid):
            xs, ys = scaled(x, y)
            r = np.array(basis(xs, ys, d))
            A.append(r); b.append(1.0)
            A.append(-r); b.append(0.0)
    res = linprog(np.zeros(n), A_ub=np.array(A), b_ub=np.array(b),
                  bounds=[(None, None)] * n, method="highs")
    return res, n


def main():
    P("TVS1 band-level probe (rectangles; NOT A GRADE). kappa = 1/2, 5.41 FITTED.")
    P("classes:", ", ".join(f"{k} S={v[2]:.0f}" for k, v in CLASSES.items()))
    for d in range(1, 7):
        res, n = feasible_2d(d)
        P(f"2D total degree {d}: {'FEASIBLE' if res.success else 'INFEASIBLE'} ({n} coefficients)")
        if res.success:
            for name, ((x0, x1), (y0, y1), val) in CLASSES.items():
                xs, ys = scaled((x0 + x1) / 2, (y0 + y1) / 2)
                v = sum(res.x[k] * basis(xs, ys, d)[k] for k in range(n))
                P(f"  {name}: S={v:+.3f} (want {val:.0f})")
            break
    P("1D (size alone), fixed margins 0.02/0.98, degree 1-9:")
    # size-only: y is dropped; reuse the 2D code with y fixed is wrong, so do it here
    screen = [(10.76, 12.16), (17.61, 17.69)]
    boost = [(14.48, 15.65), (18.57, 19.81), (19.52, 21.52)]
    for d in range(1, 10):
        n = d + 1
        A, b = [], []
        for xlo, xhi in screen:
            for x in np.linspace(xlo, xhi, 80):
                A.append([x ** k for k in range(n)]); b.append(0.02)
        for xlo, xhi in boost:
            for x in np.linspace(xlo, xhi, 80):
                A.append([-x ** k for k in range(n)]); b.append(-0.98)
        for x in np.linspace(10, 24, 300):
            A.append([x ** k for k in range(n)]); b.append(1.0)
            A.append([-x ** k for k in range(n)]); b.append(0.0)
        res = linprog(np.zeros(n), A_ub=np.array(A), b_ub=np.array(b),
                      bounds=[(None, None)] * n, method="highs")
        P(f"  1D degree {d}: {'FEASIBLE' if res.success else 'INFEASIBLE'}")
        if res.success:
            break
    P("No grade. The per-object test is TVS1 (criteria committed alone first).")
    open("probe_twovar_screen.out", "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()

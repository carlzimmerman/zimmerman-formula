#!/usr/bin/env python3
"""HEQ3 frozen check: push of a point charge as the cost goes to zero, smooth form solved on a net, against the closed form. Units a0 = 1, charge 1 (flux 1/r^2).
    python3 -B heq3_point.py -> heq3_point.out.   Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled (none enters)."""
import os
import numpy as np
from scipy.linalg import solveh_banded
from scipy.optimize import brentq

OUT, BAD, R0 = [], 0, 1.5


def P(s):
    OUT.append(s)
    print(s)


pE = lambda E: E * E / (1 + E) - E + np.log1p(E)
full = lambda r: .5 * np.log((r + 1) / (r - 1))  # int_r^inf dr/(r^2 - 1): the push's potential with no cost


def solve(b, e, n, R):
    r = np.geomspace(R0, 1.6 * R, n)
    c, d = .5 * (r[1:] + r[:-1]), np.diff(r)
    w = np.zeros(n)
    w[:-1] += .5 * d * c ** 2
    w[1:] += .5 * d * c ** 2
    y = np.maximum(full(r) - full(R), 0) + e * 1e-3
    y[-1] = 0

    def J(y):
        u = np.diff(y) / d
        return (c ** 2 * d * (np.abs(u) - np.log1p(np.abs(u)))).sum() + (w * b * y * y / (y * y + e * e)).sum() - y[0]
    for it in range(400):
        u = np.diff(y) / d
        f, f1 = c ** 2 * u / (1 + abs(u)), c ** 2 / (1 + abs(u)) ** 2 / d
        g = w * b * 2 * y * e * e / (y * y + e * e) ** 2
        g[:-1] -= f
        g[1:] += f
        g[0] -= 1
        k = w * b * np.maximum(2 * e * e * (e * e - 3 * y * y) / (y * y + e * e) ** 3, 0)
        k[:-1] += f1
        k[1:] += f1
        s = -solveh_banded(np.array([np.append(0, -f1)[:-1], k[:-1]]), g[:-1])
        t, j = 1., J(y)
        while t > 1e-9 and J(np.append(y[:-1] + t * s, 0)) > j:
            t /= 2
        y = np.append(y[:-1] + t * s, 0)
        if abs(t * s).max() < 1e-11:
            break
    return r, y


P("HEQ3 check: a point charge, flux 1/r^2, from r = 1.5. Potential of the push against 0.5 ln((r+1)/(r-1)), the closed form with no cost")
P("cost | end radius: rule p(E) = cost, net | worst miss of the potential at r = 1.5 to 4: against the closed form less its value at the end; against the closed form itself")
last = None
for b in (1e-3, 1e-4, 1e-5, 1e-6):
    E0 = brentq(lambda E: pE(E) - b, 1e-9, 9)
    R = np.sqrt(1 + 1 / E0)
    r, y = solve(b, 2e-3 * E0, 24000, R)
    Rn = r[np.searchsorted(-y, -20 * 2e-3 * E0)] + 20 * 2e-3
    m = r < 4
    a, z = abs(y[m] / (full(r[m]) - full(R)) - 1).max(), abs(y[m] / full(r[m]) - 1).max()
    ok = abs(Rn / R - 1) < .01 and a < .01
    BAD += not ok
    P(f"{b:.0e} | {R:8.3f} {Rn:8.3f} | {a:.5f} | {z:.4f}   {'PASS' if ok else 'FAIL'}")
    BAD += last is not None and z > last
    last = z
P(f"the miss against the closed form itself falls with the cost, as the end moves out. checks failed: {BAD or 'none'}")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "heq3_point.out"), "w").write("\n".join(OUT) + "\n")

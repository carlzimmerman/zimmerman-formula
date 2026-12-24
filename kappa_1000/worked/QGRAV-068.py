"""QGRAV-068: the first-order equation from empty space (D = 0) to the wall (D = 1). python3 -B QGRAV-068.py
z = sqrt(A) Z, b = B/A. Row's sign (a wall in space): z'^2 = w + v + b z^2. Expanding space: z'^2 = b z^2 - w - v. w = -ln(1-D) - D."""
import numpy as np
from scipy.integrate import solve_ivp, quad
w = lambda D: -np.log1p(-D) - D
def run(sg, v, b, z0, slope0=None, end=1 - 1e-9):
    """variable x = -ln(1-D); returns (D reached, z there, distance = Int dD/z')"""
    def rhs(x, y):
        D = -np.expm1(-x); r = sg * (x - D + v) + b * y[0] ** 2; zp = np.sqrt(max(r, 1e-300)); return [zp * np.exp(-x), np.exp(-x) / zp]
    x0, y0 = 0., [z0, 0.]
    if slope0 is not None: x0 = 1e-3; y0 = [z0 + slope0 * x0 ** 2 / 2, 0.]
    ev = lambda x, y: sg * (x + np.expm1(-x) + v) + b * y[0] ** 2 - 1e-12
    ev.terminal = True; ev.direction = -1
    s = solve_ivp(rhs, (x0, -np.log(1 - end)), y0, rtol=1e-10, atol=1e-12, events=ev); return -np.expm1(-s.t[-1]), s.y[0, -1], s.y[1, -1]
def euler(sg, v, b, z0, slope0, n=400000):       # second way: midpoint steps in D itself
    D = 1e-3; z = z0 + slope0 * D * D / 2; h = (1 - D) / n
    for _ in range(n):
        r = sg * (w(D) + v) + b * z * z
        if r <= 0: return D, z
        zm = z + h / 2 * np.sqrt(r); r = sg * (w(D + h / 2) + v) + b * zm * zm
        if r <= 0: return D, z
        z += h * np.sqrt(r); D += h
    return D, z
print("A. The row's sign. Any v, any start z(0):  D reached, z at the wall, distance to the wall")
for b in (.1, 1., 10.):
    for v in (-5., 0., .1, 1., 12.57, 50.):
        z0 = np.sqrt(max(-v, 0) / b) + .5; D, z, d = run(1, v, b, z0); print(f"   b = {b:4.1f}, v = {v:6.2f}, z(0) = {z0:5.2f}: D = {D:.6f}, z = {z:9.4f}, distance {d:7.4f}")
print("   All arrive, at finite distance. If space is to be truly empty and at rest at D = 0 then z'(0) = 0, so v = -b z(0)^2:")
for v in (-.1, -1., -10., -50.):
    b = 1.; z0 = np.sqrt(-v / b); s = (b * z0 + np.sqrt(b * b * z0 * z0 + 4 * .5)) / 2; D, z, d = run(1, v, b, z0, s); print(f"   v = {v:6.1f}: D = {D:.6f}, z = {z:9.4f}   (second way {euler(1, v, b, z0, s)[1]:9.4f})")
print("   Every v <= 0 works, and a positive v never does: the row's sign belongs to empty space with NEGATIVE energy.")
print("\nB. The sign of expanding space. At D = 0: v = b z(0)^2 > 0, slope t from t^2 - b z0 t + 1/2 = 0: real only if v >= 2/b.")
def reach(b, v): z0 = np.sqrt(v / b); r = b * b * z0 * z0 - 2; return None if r < 0 else run(-1, v, b, z0, (b * z0 + np.sqrt(r)) / 2)
for b in (.5, 1., 4., 20.):
    lo, hi = 2 / b * (1 + 1e-12), 2 / b * 50
    if reach(b, lo)[0] > 1 - 1e-6: hi = lo
    else:
        for _ in range(45):
            mid = (lo + hi) / 2; lo, hi = (lo, mid) if reach(b, mid)[0] > 1 - 1e-6 else (mid, hi)
    tests = [reach(b, hi * f)[0] for f in (1.01, 2., 10., 100.)]; z0 = np.sqrt(2 * hi / b); s = (b * z0 + np.sqrt(b * b * z0 * z0 - 2)) / 2
    print(f"   b = {b:4.1f}: least v that starts {2/b:7.4f}, least v that arrives {hi:7.4f}; at 1.01, 2, 10, 100 times that D =", " ".join(f"{t:.5f}" for t in tests), f"; z at 2 times: {reach(b, 2*hi)[1]:.4f}, second way {euler(-1, 2*hi, b, z0, s)[1]:.4f}")
print("   A half-line of v arrives, never one value; and its lower end moves with b, which needs the push's own kinetic term. The theory has none.")
print("\nC. The scaling at the wall. Universal scaling: curvature ~ (distance left)^-2. Here curvature ~ w:")
for v in (0., 1., 50.):
    b = 1.; out = []
    for e in (1e-2, 1e-4, 1e-6, 1e-8):
        D, z, d = run(1, v, b, .5, end=1 - e); left = quad(lambda t: e / np.sqrt(-np.log(e * t) - 1 + e * t + v + b * z * z), 0, 1)[0]; out.append((left, w(1 - e) * left ** 2))
    print(f"   v = {v:4.1f}: w x (distance left)^2 at 1-D = 1e-2, 1e-4, 1e-6, 1e-8:", " ".join(f"{o[1]:.1e}" for o in out))
print("   It should tend to a fixed number; it tends to zero for every v. The energy grows only like a logarithm: no wall of that kind.")
print("\nD. Second reading: the running field is ln(1+E) = -ln(1-D) = x, with a plain kinetic term: z_x^2 = x - 1 + e^-x + v + b z^2")
for b in (.5, 2.):
    for v in (0., 1., 50.):
        s = solve_ivp(lambda x, y: [np.sqrt(x - 1 + np.exp(-x) + v + b * y[0] ** 2), 1 / np.sqrt(x - 1 + np.exp(-x) + v + b * y[0] ** 2)], (0, 24 / np.sqrt(b)), [.5, 0], rtol=1e-10, atol=1e-12, dense_output=True); X = s.t[-1]
        print(f"   b = {b:3.1f}, v = {v:4.1f}: distance to infinity {s.y[1, -1]:.5f}; growth rate of z {np.log(s.y[0, -1] / s.sol(X - 1)[0]):.5f}, sqrt(b) = {np.sqrt(b):.5f}")
print("   Finite distance with one universal exponent for EVERY v.")
print("\nE. The function in the action has eps = 0.003 in it: D = E/(1+E) + eps E (threshold left aside).")
eps = .003; E = (-eps + np.sqrt(eps * eps + 4 * eps)) / (2 * eps); print(f"   D = 1 is passed at E = {E:.3f} with w = {np.log(1 + E) - E / (1 + E) + eps * E * E / 2:.3f}, dw/dD = E finite: there is no end at D = 1 at all.")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")

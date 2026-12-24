"""GRAV-061: S2 x dS2 threaded by a field of energy W. python3 -B GRAV-061.py
Units c = 1, w = 8 pi G W. Push: 4 pi G P = a E/(1+E), field a E, W = a^2/(4 pi G) (ln(1+E) - E/(1+E))."""
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
pi = np.pi
print("A. Algebra: Euclidean action of a product of two spheres, x = R^2 (sphere), y = A^2 (dS2), any W, fixed flux q = P x")
x, y, L, q, s = sp.symbols("x y L q s", positive=True); w = sp.Function("w")
I = -x - y + x * y * (L + w(q / x))
k1 = sp.diff(I, x) / y + 1 / y; Iyy, Ixy = sp.diff(I, y, 2), sp.diff(I, x, y)
print("   dI/dx = 0 gives 1/A^2 =", sp.simplify(k1.doit())); print("   dI/dy = 0 gives 1/R^2 = L + w(P)")
print("   I_yy =", Iyy, "; I_xy - 1/A^2 =", sp.simplify((Ixy - k1).doit()), "; so det = -(1/A^2)^2, zero only when 1/A^2 = 0")
kinds = {"Maxwell": (lambda P: P**2, lambda P: 2 * P, lambda P: 2.),   # w = 8 pi G P^2/2 with 4 pi G = 1
         "push, a = 1": (lambda P: 2 * (-np.log(1 - P) - P), lambda P: 2 * P / (1 - P), lambda P: 2 / (1 - P)**2)}
print("\nB. Growth of a small change of radius, full non-linear equation R'' = R (L + w(q/R^2))/2 - (1 + R'^2)/(2R), L = 1")
for name, (f, f1, f2) in kinds.items():
    for P in (.0001, .3, .6, .7):
        kk1, kk2 = 1 + f(P) - P * f1(P), 1 + f(P)
        if kk1 <= 0: continue
        R0 = kk2**-.5; Q = P * R0**2; h = kk1**.5; d = 1e-7
        r = solve_ivp(lambda t, u: [u[1], u[0] * (1 + f(Q / u[0]**2)) / 2 - (1 + u[1]**2) / (2 * u[0])], (0, 6 / h), [R0 * (1 + d), R0 * d * h], rtol=1e-12, atol=1e-15, t_eval=[2 / h, 6 / h])
        print(f"   {name:12s} P = {P:6.4f}: measured rate {np.log((r.y[0][1]/R0-1)/(r.y[0][0]/R0-1))/(4/h):8.5f}, sqrt(1/A^2) = {h:8.5f}")
print("\nC. Field at which the mode dies. Condition 1: 1/A^2 = 0 (real growth). Condition 2: second derivative at fixed four-volume = 0 (Euclidean mode).")
P = brentq(lambda P: 1 - P**2, .1, 5); print(f"   Maxwell, 1: w = {P*P:.6f} L (known ultracold point: R^2 = 1/(2L): here {1/(1+P*P):.6f}/L)")
P2 = brentq(lambda P: -2 * (1 - P**2) + 2 * P**2, .1, 5); print(f"   Maxwell, 2: w = {P2**2:.6f} L")
print(f"   Read as a pull g with W = g^2/(8 pi G), g = a0: kappa = {(8*pi)**.5:.3f} and {(4*pi)**.5:.3f}")
print("   Push: condition 1 is L c^4/a0^2 = 2 (E - ln(1+E)); condition 2 is L c^4/a0^2 = E^2 + 2E - 2 ln(1+E)")
for l in (.01, .1, 1., 10., 1e4):
    e1 = brentq(lambda E: 2 * (E - np.log1p(E)) - l, 1e-9, 1e9); e2 = brentq(lambda E: E * E + 2 * E - 2 * np.log1p(E) - l, 1e-9, 1e9)
    print(f"   L c^4/a0^2 = {l:9.2f} (kappa = {(8*pi/l)**.5:7.3f}): field / a0 = {e1:10.4f} / {e2:9.4f}, a solution always")
print("   Field set to a0 by hand (E = 1): kappa =", *(f"{(8*pi/v)**.5:.3f}" for v in (2 * (1 - np.log(2)), 3 - 2 * np.log(2))))
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")

# GEOM-038: Christodoulou-Yau bound, Int [H^2 + (2/3) R + (2/3)|traceless bending|^2] <= 16 pi for a stable sphere of constant bending H, in space with a mass, Lambda and push energy.
# Slice dr^2/f + r^2 dOmega^2, f = 1 - 2 m(r)/r - r^2/L^2 (m = G M/c^2, L = c/H_L), G = c = 1; m' = 4 pi r^2 rho, rho = energy density other than the vacuum's.
import numpy as np, sympy as sp
from scipy.optimize import minimize_scalar
r, L, th, ph = sp.symbols('r L theta phi', positive=True); m = sp.Function('m')(r); f = 1 - 2 * m / r - r**2 / L**2
X = (r, th, ph); g = sp.diag(1 / f, r**2, r**2 * sp.sin(th)**2); gi = g.inv()
Ga = [[[sum(gi[i, l] * (g[l, j].diff(X[k]) + g[l, k].diff(X[j]) - g[j, k].diff(X[l])) for l in range(3)) / 2 for k in range(3)] for j in range(3)] for i in range(3)]
Ric = lambda j, k: sum(Ga[i][j][k].diff(X[i]) - Ga[i][j][i].diff(X[k]) + sum(Ga[i][i][l] * Ga[l][j][k] - Ga[i][k][l] * Ga[l][j][i] for l in range(3)) for i in range(3))
R = sp.simplify(sum(gi[i, i] * Ric(i, i) for i in range(3))); H2 = 4 * f / r**2
print("1. The bound for a round sphere, straight from the metric")
B = sp.simplify(4 * sp.pi * r**2 * (H2 + sp.Rational(2, 3) * R) / (16 * sp.pi)); print("   left side / 16 pi =", sp.expand(B), "  (contains L:", B.has(L), ")")
print("2. Second way: the first wobble that keeps the volume (a shift, l = 1): 2/r^2 - Ric(n,n) - |bending|^2 must be >= 0")
S = sp.simplify(2 / r**2 - f * Ric(0, 0) - 2 * f / r**2); print("   margin =", sp.expand(S), "  (contains L:", S.has(L), ")")
print("   same condition:", sp.simplify(S * r**2 / 3 - (1 - B)) == 0, "-> stable while 3 m >= r m', that is: mean density inside >= density at the wall. The vacuum is gone from it.")
print("3. Can the wall sit on the border?  Calm charge at rest, wall energy W = (a0^2/4piG) w(E), w = ln(1+E) - E/(1+E), E = g/a0. Border: r = 3 E/w (units c^2/a0); then 2m/r = 6 E^2/w")
w = lambda E: np.log1p(E) - E / (1 + E)
a = minimize_scalar(lambda E: 3 * E / w(E), bounds=(.1, 50), method="bounded"); E = np.geomspace(1e-3, 1e6, 400001); y = 3 * E / w(E); i = y.argmin()
print(f"   smallest such r over all masses: {a.fun:.3f} c^2/a0 at E = {a.x:.3f} (by a list of values: {y[i]:.3f} at {E[i]:.3f})")
z = 6 * E**2 / w(E); print(f"   smallest 2m/r on the border: {z.min():.3f} (series for small E: 6 E^2/(E^2/2) = 12). Space outside a hole needs 2m/r < 1: never on the border.")
F = np.sqrt(8 * np.pi / 3); print(f"   if one put r = c/H_L all the same: kappa = {a.fun*F:.1f} canonical, {a.fun*F*np.sqrt(.685):.1f} alt")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")

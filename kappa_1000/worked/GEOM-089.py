# GEOM-089: does the growing quantity on the level surfaces of the deep law choose a ratio a0^2/(c^4 Lambda)?
# Deep law in empty space: div(|grad Phi| grad Phi) = 0, the "power three" equation. Round a mass, Phi = sqrt(G M a0) v, v of unit flux: Int |grad v|^2 dA = 4 pi.
# Growing quantity (power -> 3 limit of the known one): F = e^v [4 pi + Int |grad v|^2 dA - Int H |grad v| dA], H = mean curvature. Units m = 1.
import numpy as np, sympy as sp
r, m, L, b = sp.symbols("r m Lambda beta", positive=True); f = 1 - 2 * m / r - L * r**2 / 3          # still slice round a mass, vacuum energy Lambda
gv = 1 / r; H = 2 * sp.sqrt(f) / r                                                                      # unit flux: |grad v| = 1/r for every f; v' = 1/(r sqrt f)
br = sp.simplify(4 * sp.pi + 4 * sp.pi * r**2 * gv**2 - 4 * sp.pi * r**2 * H * gv); print("1. bracket for one mass with Lambda:", br, " (no a0 in it)")
dF = br / (4 * sp.pi) + r * sp.sqrt(f) * sp.diff(br, r) / (4 * sp.pi)                                    # (dF/dv) / (4 pi e^v)
print("   growth dF/dv = 4 pi e^v [(1 - sqrt f)^2 + Lambda r^2]:", sp.simplify(sp.expand(dF - ((1 - sp.sqrt(f))**2 + L * r**2))) == 0, "- a sum of squares, so it grows for every Lambda >= 0")
print("2. smallest dF/dv / (4 pi e^v) between the two horizons, by numbers")
g = sp.lambdify((r, m, L), dF)
for lam in (0., 1e-4, 1e-3, 1e-2, .05, .1, .11):
    if lam: q = np.roots([-lam / 3, 0, 1, -2]); q = np.sort(q[np.abs(q.imag) < 1e-9].real); lo, hi = q[q > 0][:2]
    else: lo, hi = 2., 1e4
    x = np.linspace(lo * (1 + 1e-9), hi * (1 - 1e-9), 200001); y = g(x, 1., lam); print(f"   Lambda m^2 = {lam:<7g} from r = {lo:.3f} to {hi:.1f}: smallest {np.nanmin(y):+.4f}, largest {np.nanmax(y):+.4f} -> {'grows all the way' if np.nanmin(y) >= -1e-9 else 'does not grow'}")
print("3. leaving the potential at its true size, Phi = beta v with beta = sqrt(G M a0)/c^2, in flat empty space: bracket =", sp.factor(4 * sp.pi + 4 * sp.pi * b**2 - 8 * sp.pi * b), ": zero (as it must be with no mass) only for beta = 1.")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")

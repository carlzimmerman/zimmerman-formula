"""Two routes worked out by hand before the judging, checked here with numbers. python3 -B quick_kills.py
Units: push energy a0^2/(4 pi G), flux a0/(4 pi G), pull a0."""
import numpy as np
from scipy.integrate import quad
print("A. A capped push that must carry the vacuum's weight out of the static patch (GEOM-002, GLOBAL-001, OPT-020)")
print("   Field equation of the push at rest in a static metric: D_i(N P^i) = N x source, N = cos(q) the clock rate, q the angle on the half three-sphere.")
for q in (.3, .8, 1.2, 1.5, 1.57):
    vol = quad(lambda t: np.cos(t) * np.sin(t) ** 2, 0, q)[0]; need = 3 * vol / (np.sin(q) ** 2 * np.cos(q)); print(f"   q = {q:4.2f}: flux needed / (source x L/3) = {need:9.3f}, tan(q) = {np.tan(q):9.3f};  without the clock rate {3 * quad(lambda t: np.sin(t) ** 2, 0, q)[0] / np.sin(q) ** 2:6.3f}")
print("   With the clock rate the flux needed is c H_L tan(q)/(4 pi G) for a source 2 rho_DE: it grows without end toward the horizon, so NO cap suffices for the whole patch.")
print("   The number 3 pi/4 (or 3 pi/8) rests on leaving the clock rate out. The three routes end here.\n")
print("B. The field behind the push whose own energy needs a floor (OWN-006)")
print("   W = min over s of exp(s) D^2/2 + U(s). With D = E/(1+E) + eps E one finds U = ln(1+E) - E/(1+E) - E^2/(2(1+E)): eps drops out.")
for eps in (0., .003, .01):
    out = []
    for E in (1., 10., 100., 1000.):
        D = lambda e: e / (1 + e) + eps * e; W = quad(lambda e: e * (1 / (1 + e) ** 2 + eps), 0, E, limit=400)[0]; out.append((W - E * D(E) / 2, np.log(1 + E) - E / (1 + E) - E * E / (2 * (1 + E))))
    print(f"   eps = {eps:5.3f}: U at E = 1, 10, 100, 1000 by integration", " ".join(f"{a:9.4f}" for a, b in out), "| formula", " ".join(f"{b:9.4f}" for a, b in out))
print("   U falls like -E/2 for every eps, so it has no floor and no constant is singled out. The route ends here.")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")

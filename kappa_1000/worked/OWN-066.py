"""OWN-066: the one hole whose three horizons meet, with charge equal to mass. Three readings of 'mass'. python3 -B OWN-066.py
Units c^4/(a0 G) for mass. E = push over a0 at the horizon, D = E/(1+E), B = E D, v = E - ln(1+E) the vacuum energy the triple meeting asks for."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
w = lambda x: -np.log1p(-x) - x
def parts(E): D = E / (1 + E); B = E * D; b = (2 * B) ** 1.5; return 1 / (2 * E), .5 / np.sqrt(2 * B), (E - np.log1p(E)) / (3 * b), quad(lambda t: t * t * w(D / t ** 2), 1, np.inf, limit=400)[0] / b
def roots(f): g = np.geomspace(1e-3, 1e4, 1500); y = [f(*parts(e)) for e in g]; return [brentq(lambda e: f(*parts(e)), g[i], g[i + 1]) for i in range(len(g) - 1) if y[i] * y[i + 1] < 0]
for n, f in (("whole mass: hole without vacuum, plus push field outside", lambda q, m, u, j: q - (m - u + j)), ("everything inside the horizon, vacuum included", lambda q, m, u, j: q - m), ("inside the horizon, vacuum taken off", lambda q, m, u, j: q - (m - u)), ("inside the horizon with vacuum, plus push field outside", lambda q, m, u, j: q - (m + j))):
    r = roots(f); print(f"charge = {n}:", "; ".join(f"E = {e:.5f}, rho_DE c^2 = {e - np.log1p(e):.4f} units, kappa = {np.sqrt(4 * np.pi / (e - np.log1p(e))):.2f}" for e in r) or "no such hole")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")

"""ELAST-066: hole opening in a rubber made of the law's own energy. python3 -B ELAST-066.py
Unit of energy and tension: a0^2/(4 pi G). kappa = sqrt(4 pi/s) if the tension s is the vacuum energy."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
kap = lambda s: np.sqrt(4 * np.pi / s)
# each reading: slopes of the energy along (radial stretch a, sideways stretch b)
def summed(f): return lambda a, b: (f(a), f(b))
def length(h):                       # energy depends only on the length of (stretch - 1), h(e) = slope
    def s(a, b):
        e = np.sqrt((a - 1) ** 2 + 2 * (b - 1) ** 2)
        return (0., 0.) if e == 0 else (h(e) * (a - 1) / e, h(e) * (b - 1) / e)
    return s
R = [("control: neo-Hookean, modulus 1 (known answer 5/2)", summed(lambda L: L - 1 / L)),
     ("partner E - ln(1+E), L = 1+E, three directions (THE ROW)", summed(lambda L: 1 - 1 / L)),
     ("energy W itself, L = 1+E, three directions", summed(lambda L: 1 / L - 1 / L ** 2)),
     ("energy W, inverse stretch L = 1/(1+E)", summed(lambda L: 1 - 1 / L)),
     ("partner, inverse stretch L = 1/(1+E)", summed(lambda L: 1 / L - 1 / L ** 2)),
     ("whole law with gravity's part, L = 1+g/a0", summed(lambda L: (L - 1) ** 2 / L)),
     ("partner, one direction only (radial)", lambda a, b: (1 - 1 / a, 0.)),
     ("energy W, one direction only (radial)", lambda a, b: (1 / a - 1 / a ** 2, 0.)),
     ("partner, of the length of (L-1), as the law has it", length(lambda e: e / (1 + e))),
     ("energy W, of the length of (L-1)", length(lambda e: e / (1 + e) ** 2))]
print("A. Constant volume: tension far away at which a hole opens (way 1: Ball's integral over stretch; way 2: force balance over radius)")
for name, s in R:
    def ball(v):
        fa, fb = s(v ** -2, v); return (-2 * v ** -3 * fa + 2 * fb) / (v ** 3 - 1)
    def bal(r):                      # a point hole opened to radius 1; R^3 = r^3 - 1
        v = r / (r ** 3 - 1) ** (1 / 3); a = v ** -2; fa, fb = s(a, v); return 2 * (v * fb - a * fa) / r
    lo = 1 + 1e-6
    w1 = quad(ball, lo, 2, limit=400)[0] + quad(lambda u: ball(1 / u) / u ** 2, 0, .5, limit=400)[0]
    w2 = quad(lambda t: bal(1 + t ** 3) * 3 * t ** 2, 1e-5, 1, limit=400)[0] + quad(lambda u: bal(1 / u) / u ** 2, 1e-3, .5, limit=400)[0]
    bad = min(ball(v) for v in np.linspace(1.001, 4, 3000)) < 0
    print(f"   {name:58s} {w1:8.4f} {w2:8.4f}   kappa {kap(w1):6.3f}" + ("   (not a sound rubber: energy falls when sheared a little)" if bad else ""))
print("   kappa between 0.29 and 0.83 would need a tension of", f"{4*np.pi/.83**2:.0f} to {4*np.pi/.29**2:.0f} units.\n")
print("B. Volume free to change (the logarithms then do not cancel)")
print("   Equilibrium r'' = 2 r'/R - 2 r'^2/r is solved exactly by r^3 = c R^3 + A. Radial true tension = (R/r)^2 - 1/c.")
print("   At a hole's wall (R = 0) that is -1/c, never zero: the wall cannot be free, so NO hole opens at any stretch.")
rng = np.random.default_rng(1); worst = 0
for c, A, X in rng.uniform(.2, 3, (200, 3)):
    r = (c * X ** 3 + A) ** (1 / 3); r1 = c * X ** 2 / r ** 2; r2 = 2 * c * X / r ** 2 - 2 * r1 ** 2 / r
    worst = max(worst, abs(r2 - (2 * r1 / X - 2 * r1 ** 2 / r)))
print(f"   Check of the solution at 200 random places, worst misfit {worst:.1e}.")
m = minimize_scalar(lambda L: -(1 - 1 / L) / L ** 2, bounds=(1, 5), method="bounded")
print(f"   What gives way instead is even swelling: greatest true tension {-m.fun:.4f} (= 4/27) at L = {m.x:.3f}, kappa {kap(-m.fun):.2f}; greatest pull per old area 1, kappa {kap(1):.2f}.\n")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")

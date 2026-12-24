# QGRAV-077: massive ten-dimensional supergravity (Romans). Flux number n: its energy, and the pull of the n strings that must hang on every point charge (D0-brane). Units hbar = c = 1.
import sympy as sp
n, al, g, V = sp.symbols("n alpha g V", positive=True); two_k2 = (2 * sp.pi)**7 * al**4          # string length^2 alpha, coupling g, hidden volume V, 2 kappa_10^2
F0 = n / (2 * sp.pi * sp.sqrt(al)); rho = F0**2 / (2 * two_k2) * V; G = two_k2 * g**2 / (16 * sp.pi * V)      # flux quantum; energy per volume of our space; Newton's constant
pull = n / (2 * sp.pi * al) * (g * sp.sqrt(al)); k = sp.simplify(pull / sp.sqrt(G * rho))        # n strings of tension 1/(2 pi alpha) over the mass 1/(g sqrt alpha)
print("pull =", sp.simplify(pull), " G rho =", sp.simplify(G * rho)); print("pull / sqrt(G rho) =", k, "=", round(float(k), 3), "(n, alpha, g and V all drop out)")
print("second way, one set of numbers put in:", round(float((pull / sp.sqrt(G * rho)).subs({n: 3, al: sp.Rational(7, 10), g: sp.Rational(1, 5), V: 11})), 3))
print("kappa = 1/2 needs a pull", round(float(k) / .5, 1), "times weaker")
print("How the energy depends on what was held fixed, at fixed Newton constant: rho G^2 ~", sp.simplify(rho * G**2 / (n**2)).subs(sp.pi, 1), ": grows with g and falls with V, so both roll away unless something else holds them, and that something has an energy of its own")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")

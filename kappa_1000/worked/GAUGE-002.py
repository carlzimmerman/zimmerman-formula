"""GAUGE-002: can a flow driven by the stress tensor turn a free push field plus a constant into the law's energy plus a constant? python3 -B GAUGE-002.py
Units a0^2/(4 pi G). w(x) = -ln(1-x) - x, x = 4 pi G |P|/a0; energy density w + v, sideways pressure x w' - w - v. Flow time = 1/(a0^2/4 pi G)."""
import numpy as np, sympy as sp
x, v, al, be, ga = sp.symbols("x v al be ga"); w = -sp.log(1 - x) - x; rho = w + v; pt = x * sp.diff(w, x) - rho
lhs = -(rho - x * sp.diff(w, x) / 2); rhs = al * rho ** 2 + be * rho * pt + ga * pt ** 2; ser = sp.expand(sp.series(lhs - rhs, x, 0, 6).removeO()); c = [sp.factor(ser.coeff(x, i)) for i in range(6)]
print("flow equation with the most general quadratic in the stress tensor, order by order in the flux (each line must be zero):")
for i, a in enumerate(c): print("  order", i, ":", a)
print("solutions with v free:", sp.solve(c[:5], [v, al, be, ga], dict=True), "| with v = 0:", sp.solve([a.subs(v, 0) for a in c[:5]], [al, be, ga], dict=True))
print("check of the method: Born-Infeld energy sqrt(1 + x^2) - 1 + v under the same flow:"); wb = sp.sqrt(1 + x ** 2) - 1; rb = wb + v; pb = x * sp.diff(wb, x) - rb; sb = sp.expand(sp.series(-(rb - x * sp.diff(wb, x) / 2) - al * rb ** 2 - be * rb * pb - ga * pb ** 2, x, 0, 9).removeO()); print("  ", sp.solve([sb.coeff(x, i) for i in (0, 2, 4, 6, 8)], [v, al, be, ga], dict=True))
print("a free function of the stress tensor instead: O = rho^2 f(pt/rho) with f read off from the law, for any v you like:")
W, L, Rn, Pn = (sp.lambdify((x, v), a) for a in (w, lhs, rho, pt)); X = np.linspace(.01, .99, 400)
for vv in (.02, .3, 1., 50.3): y = Pn(X, vv) / Rn(X, vv); f = L(X, vv) / Rn(X, vv) ** 2; print(f"   v = {vv:5.2f}: pt/rho runs one way only: {bool((np.diff(y) > 0).all())}, so f exists; f at empty space = {-1 / vv:.3f}, kappa = {np.sqrt(4 * np.pi / vv):.2f}")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")

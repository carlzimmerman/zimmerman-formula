"""SHO9d. Separate scalar: L=-F(X), X=(dphi)^2 (mostly plus), force f=|grad phi|, sourced so that F'(f^2) f = gN (units)."""
import sympy as sp

e, X, pt, px, pz = sp.symbols('e X pt px pz')
f0 = sp.Rational(1, 3)
for T in (lambda X: X**sp.Rational(3, 2), lambda X: X + sp.log(1 + X), lambda X: -sp.sqrt(1 - X)):
    s = -T(-e**2 * pt**2 + e**2 * px**2 + (f0 + e * pz)**2).diff(e, 2).subs(e, 0) / 2
    F1 = sp.diff(T(X), X).subs(X, f0**2)
    F2 = sp.diff(T(X), X, 2).subs(X, f0**2)
    assert sp.simplify(s - (F1 * pt**2 - F1 * px**2 - (F1 + 2 * f0**2 * F2) * pz**2)) == 0
print("[1] L2 = F' phidot^2 - F' (d_perp phi)^2 - (F'+2XF'')(d_par phi)^2  (checked on 3 test functions)")
f = sp.Symbol('f', positive=True)
for T in (lambda X: X**sp.Rational(3, 2), lambda X: X + sp.log(1 + X), lambda X: -sp.sqrt(1 - X)):
    gN = f * sp.diff(T(X), X).subs(X, f**2)
    assert sp.simplify(gN.diff(f) - (sp.diff(T(X), X) + 2 * X * sp.diff(T(X), X, 2)).subs(X, f**2)) == 0
print("[2] gN = f F'(f^2) gives d gN/d f = F'+2XF''")
print("[3] F'>0 (no ghost) and F'+2XF''>0 (no radial gradient instability) => d f/d gN = 1/(F'+2XF'') > 0: the force must RISE with gN.")
print("    On a falling branch F'+2XF''<0: rate = c k sqrt(|F'+2XF''|/F') for radial waves, i.e. of order c k.")
print("    Constant force only as the limit F'+2XF'' -> infinity.")
x = sp.Symbol('x', positive=True)
sol = x / sp.sqrt(1 + x**2)
assert sp.simplify(sol / sp.sqrt(1 - sol**2) - x) == 0
print("    example F=-sqrt(1-X): f = gN/sqrt(1+gN^2), limit", sp.limit(sol, x, sp.oo), "(rises, saturates, never falls)")

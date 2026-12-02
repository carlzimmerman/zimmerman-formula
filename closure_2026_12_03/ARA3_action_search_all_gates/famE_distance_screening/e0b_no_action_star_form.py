#!/usr/bin/env python3
"""famE / e0b_no_action_star_form.py -- G0 for the (*)-form (the operator the lead specified for E3):
    lap Phi_N = 4 pi G rho,   div[ mu(|grad Phi|) grad Phi + Z_s(x) grad phi ] = 4 pi G rho,   Phi = Phi_N + phi.
Claim: for a screen coefficient that varies in space (Z_s' != 0) there is no local Lagrangian L(Phi_N, phi) whose Euler-Lagrange
equations are equivalent to this pair, so the (*)-form has no action (and so no momentum conservation).
Method (Helmholtz condition, exact symbolic algebra): a variational system's linearisation is formally self-adjoint after
multiplication by some invertible matrix P(x) of functions (the equations may be combined before they are derived). The
linearisation about any background is, in one dimension (enough for a counter-example),
    L = [[ d^2 , 0 ], [ d mu d , d (mu + Z) d ]]  acting on (dPhi_N, dphi)   (mu(x) > 0 the background AQUAL coefficient).
P L is formally self-adjoint iff (P L)_12 = adjoint((P L)_21) and the diagonal entries are self-adjoint. Writing
P = [[a, b], [c, d]] with functions a..d and matching the coefficients of f'', f' and f for arbitrary mu(x), Z(x) gives the
conditions solved below. Twin (--twin): Z constant; then an invertible P exists (the check flips).
"""
import sys

import sympy as sp

TWIN = "--twin" in sys.argv
x = sp.Symbol("x")
f = sp.Function("f")(x)
mu = sp.Function("mu")(x)
Z = sp.Symbol("Z0") if TWIN else sp.Function("Z")(x)
a, b, c, d = [sp.Function(n)(x) for n in "abcd"]


def D(coef, g):
    return sp.diff(coef * sp.diff(g, x), x)


def adj(op_coeffs):
    """formal adjoint of A2 f'' + A1 f' + A0 f is (A2 f)'' - (A1 f)' + A0 f; return its coefficients."""
    A2, A1, A0 = op_coeffs
    e = sp.diff(A2 * f, x, 2) - sp.diff(A1 * f, x) + A0 * f
    e = sp.expand(e)
    return [sp.simplify(e.coeff(sp.diff(f, x, 2))), sp.simplify(e.coeff(sp.diff(f, x)).subs(sp.diff(f, x, 2), 0)),
            sp.simplify(e.subs({sp.diff(f, x, 2): 0, sp.diff(f, x): 0}) / f)]


def coeffs(e):
    e = sp.expand(e)
    c2 = e.coeff(sp.diff(f, x, 2))
    c1 = (e - c2 * sp.diff(f, x, 2)).expand().coeff(sp.diff(f, x))
    c0 = sp.simplify((e - c2 * sp.diff(f, x, 2) - c1 * sp.diff(f, x)) / f)
    return [sp.simplify(c2), sp.simplify(c1), c0]


# entries of P L acting on f
L11 = sp.diff(f, x, 2)
L12 = 0
L21 = D(mu, f)
L22 = D(mu + Z, f)
PL12 = coeffs(a * L12 + b * L22) if True else None
PL21 = coeffs(c * L11 + d * L21)
cond = [sp.simplify(u - v) for u, v in zip(PL12, adj(PL21))]
print("conditions (P L)_12 = adjoint((P L)_21), coefficients of f'', f', f:")
for k, e in enumerate(cond):
    print(f"   [{k}] {e} = 0")
# second-order condition: b (mu + Z) = c + d mu for arbitrary mu(x) -> b = d and b Z = c (separate the mu-dependence)
eq2 = sp.expand(cond[0])
# treat mu and its derivatives as independent: collect
mu_syms = {mu: sp.Symbol("m0"), sp.diff(mu, x): sp.Symbol("m1"), sp.diff(mu, x, 2): sp.Symbol("m2")}
polys = []
for e in cond:
    e2 = sp.expand(e.subs({sp.diff(mu, x, 2): sp.Symbol("m2")}).subs({sp.diff(mu, x): sp.Symbol("m1")}).subs({mu: sp.Symbol("m0")}))
    polys.append(sp.Poly(e2, sp.Symbol("m0"), sp.Symbol("m1"), sp.Symbol("m2")))
eqs = []
for p_ in polys:
    eqs += [sp.simplify(cf) for cf in p_.coeffs()]
eqs = [e for e in eqs if e != 0]
print("independent equations (mu arbitrary):")
for e in eqs:
    print("   ", e, "= 0")
# the two second-order (mu-coefficient) equations give d = b and c = Z b; substitute and read what is left
sub = {d: b, c: Z * b}
rest = []
for e in eqs:
    r_ = sp.simplify(sp.expand(e.subs(sub).doit()))
    if r_ != 0 and r_ not in rest:
        rest.append(r_)
print("after d = b, c = Z b the remaining conditions are:")
for r_ in rest:
    print("   ", r_, "= 0")
# with b' = 0 (from the d' equation) every remaining condition is proportional to b Z' (or its derivative)
bp0 = {sp.diff(b, x): 0, sp.diff(b, x, 2): 0}
left = [sp.simplify(r_.subs(bp0)) for r_ in rest]
left = [l_ for l_ in left if l_ != 0]
print("with b' = 0:", left)
forced_zero = any(sp.simplify(l_ / (b * sp.diff(Z, x))).is_number for l_ in left) if not TWIN else len(left) > 0
ok = forced_zero if not TWIN else (not forced_zero)
detail = ("Z' != 0 forces b = 0, hence c = d = 0: P is singular, no combination of the two equations is variational -> no action"
          if forced_zero else "with Z constant nothing forces b = 0: P = [[a, b],[Z b, b]] is invertible and a Lagrangian exists")
print(("[PASS] " if ok else "[FAIL] ") + ("(twin, constant Z) " if TWIN else "") + detail)
sys.exit(0 if ok else 1)

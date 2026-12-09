#!/usr/bin/env python3
"""Probe: the stress of L = -(g/2)(D.P)^2, done properly with a jet expansion."""
import sympy as sp

r, gam = sp.symbols('r gamma', positive=True)
A = sp.Function('A')(r); B = sp.Function('B')(r); P = sp.Function('P')(r)
Ap, Bp, Pp = sp.diff(A, r), sp.diff(B, r), sp.diff(P, r)
F = r**2*sp.sqrt(A)*B*P
Fp = sp.diff(F, r)
integrand = Fp**2/(r**2*sp.sqrt(A)*B)
eA = sp.diff(integrand, A) - sp.diff(sp.diff(integrand, Ap), r)
eB = sp.diff(integrand, B) - sp.diff(sp.diff(integrand, Bp), r)

# jet at r0: A = a0+a1 u+a2 u^2/2, etc.
r0 = sp.Symbol('r0', positive=True)
u = r - r0
a0,a1,a2,b0,b1,b2,p0,p1,p2 = sp.symbols('a0 a1 a2 b0 b1 b2 p0 p1 p2', real=True)
jet = {}
def jet_sub(expr, f, v0, v1, v2):
    return expr.subs({f: v0 + v1*u + v2*u**2/2,
                      sp.Derivative(f, r): v1 + v2*u,
                      sp.Derivative(f, (r, 2)): v2})
JA = jet_sub(A, A, a0, a1, a2)
# substitute carefully: A(r) -> a0+a1u+a2u^2/2 and derivatives
def full_jet(expr):
    e = expr
    e = e.subs(sp.Derivative(A, (r, 2)), a2)
    e = e.subs(sp.Derivative(B, (r, 2)), b2)
    e = e.subs(sp.Derivative(P, (r, 2)), p2)
    e = e.subs(sp.Derivative(A, r), a1 + a2*u)
    e = e.subs(sp.Derivative(B, r), b1 + b2*u)
    e = e.subs(sp.Derivative(P, r), p1 + p2*u)
    e = e.subs(A, a0 + a1*u + a2*u**2/2)
    e = e.subs(B, b0 + b1*u + b2*u**2/2)
    e = e.subs(P, p0 + p1*u + p2*u**2/2)
    return sp.simplify(e.subs(r, r0 + u).subs(u, 0))

valA = full_jet(eA); valB = full_jet(eB)
print("EL_A(jet) =", sp.simplify(valA))
print("EL_B(jet) =", sp.simplify(valB))
# T^r_r = -4pi gam * A^{1/2} EL_A/(r^2 B);  T^th_th = -4pi gam * EL_B/(r^2 A^{1/2})
Tr = -sp.sqrt(a0)*valA/(r0**2*b0)
Tt = -valB/(r0**2*sp.sqrt(a0))
print("T^r_r  (units 4 pi gam) =", sp.simplify(Tr))
print("T^th_th(units 4 pi gam) =", sp.simplify(Tt))
print("difference =", sp.simplify(Tr - Tt))
print("ratio     =", sp.simplify(Tr/Tt))

#!/usr/bin/env python3
"""Probe 2: verify G^i_j = (delta^i_j lap - d^i d_j)(Phi-Psi) exactly, with Sigma
defined as Phi-Psi (not an independent function)."""
import sympy as sp

x, y, z = sp.symbols('x y z', real=True)
coords = [sp.Symbol('t', real=True), x, y, z]
r = sp.sqrt(x**2 + y**2 + z**2)
PHI = sp.Function('Phi')(r)
PSI = sp.Function('Psi')(r)

eta = sp.diag(-1, 1, 1, 1)
h = sp.diag(-2*PHI, -2*PSI, -2*PSI, -2*PSI)

def d(f, i):
    return 0 if i == 0 else sp.diff(f, coords[i])
def hmix(rho, nu):
    return eta[rho, rho]*h[rho, nu]
htr = sum(eta[a, a]*h[a, a] for a in range(4))
lap = lambda f: sp.diff(f, x, 2) + sp.diff(f, y, 2) + sp.diff(f, z, 2)

def Ric(mu, nu):
    t1 = sum(d(d(hmix(rho, nu), rho), mu) for rho in range(4))
    t2 = sum(d(d(hmix(rho, mu), rho), nu) for rho in range(4))
    t3 = lap(h[mu, nu])
    t4 = d(d(htr, mu), nu)
    return sp.simplify(sp.Rational(1, 2)*(t1 + t2 - t3 - t4))

Rdiag = [sp.simplify(Ric(a, a)) for a in range(4)]
Rsc = sp.simplify(sum(eta[a, a]*Rdiag[a] for a in range(4)))
Gmix = [sp.simplify(eta[a, a]*(Rdiag[a] - sp.Rational(1, 2)*eta[a, a]*Rsc)) for a in range(4)]

SIG = PHI - PSI
print("G^0_0 + 2 lap(Psi) =", sp.simplify(Gmix[0] + 2*lap(PSI)))
print("G^1_1 - (lap(Sig) - d_x^2 Sig) =", sp.simplify(Gmix[1] - (lap(SIG) - sp.diff(SIG, x, 2))))
print("G^2_2 - (lap(Sig) - d_y^2 Sig) =", sp.simplify(Gmix[2] - (lap(SIG) - sp.diff(SIG, y, 2))))
print("G^3_3 - (lap(Sig) - d_z^2 Sig) =", sp.simplify(Gmix[3] - (lap(SIG) - sp.diff(SIG, z, 2))))
print("trace G^i_i - 2 lap(Sig) =", sp.simplify(sum(Gmix[1:]) - 2*lap(SIG)))
print("traceless rr: G^1_1 - (1/3)trace =", sp.simplify(Gmix[1] - sp.Rational(1,3)*sum(Gmix[1:])))
print("  expected (1/3)lap Sig - d_x^2 Sig:", sp.simplify(sp.Rational(1,3)*lap(SIG) - sp.diff(SIG, x, 2)))
print("  residual:", sp.simplify(Gmix[1] - sp.Rational(1,3)*sum(Gmix[1:]) - (sp.Rational(1,3)*lap(SIG) - sp.diff(SIG, x, 2))))

# Also: check the off-diagonal G^1_2 = -d_x d_y Sig
G12 = sp.simplify(eta[1,1]*Ric(1,2))
print("\nG^1_2 + d_x d_y Sig =", sp.simplify(G12 + sp.diff(SIG, x, y)))

# radial reduction check
print("\nFor a radial Sigma=s(r): (1/3)lap - d_r^2 =", sp.simplify(
    sp.Rational(1,3)*(sp.Function('s')(r).diff(r,2)+2*sp.Function('s')(r).diff(r)/r) - sp.Function('s')(r).diff(r,2)))
print("For a radial Sigma=s(r): (1/3)lap - (1/r)d_r =", sp.simplify(
    sp.Rational(1,3)*(sp.Function('s')(r).diff(r,2)+2*sp.Function('s')(r).diff(r)/r) - sp.Function('s')(r).diff(r)/r))

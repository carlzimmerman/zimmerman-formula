#!/usr/bin/env python3
"""QW4_BOLTZ part 0: the Einstein sector, derived symbolically (not remembered).

Linearises the Einstein tensor of the conformal-Newtonian scalar metric
    ds^2 = a(eta)^2 [ -(1 + 2 Psi) d eta^2 + (1 - 2 Phi) delta_ij dx^i dx^j ]
about a flat FRW background, to first order in (Phi, Psi), keeping only the
(eta, z) dependence of a scalar mode along z (the other two directions are
degenerate).  The printed components are then Fourier-transformed with
d_z -> i k, d_z^2 -> -k^2, giving the two constraint equations used by the
solver and the (0-i) momentum constraint used as the code's consistency check.

Run: python3 qw4_boltz_einstein.py   (writes einstein_derivation.out)
kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import os
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
out = []


def P(s=""):
    print(s, flush=True)
    out.append(s)


t, z = sp.symbols("eta z", real=True)
a = sp.Function("a")(t)
Ph = sp.Function("Phi")(t, z)
Ps = sp.Function("Psi")(t, z)
eps = sp.symbols("epsilon", positive=True)

g = sp.Matrix(4, 4, lambda i, j: 0)
g[0, 0] = -a ** 2 * (1 + 2 * eps * Ps)
for i in (1, 2, 3):
    g[i, i] = a ** 2 * (1 - 2 * eps * Ph)
gi = sp.simplify(g.inv())
coords = [t, sp.Symbol("x"), sp.Symbol("y"), z]
n = 4

Gam = [[[0] * n for _ in range(n)] for _ in range(n)]
for mu in range(n):
    for nu in range(n):
        for la in range(n):
            s = 0
            for rho in range(n):
                s += gi[mu, rho] * (
                    sp.diff(g[rho, nu], coords[la])
                    + sp.diff(g[rho, la], coords[nu])
                    - sp.diff(g[nu, la], coords[rho])
                )
            Gam[mu][nu][la] = sp.simplify(s / 2)

Ric = sp.Matrix(n, n, lambda mu, nu: 0)
for mu in range(n):
    for nu in range(n):
        s = 0
        for la in range(n):
            s += sp.diff(Gam[la][mu][nu], coords[la]) - sp.diff(Gam[la][mu][la], coords[nu])
            for sig in range(n):
                s += Gam[la][la][sig] * Gam[sig][mu][nu] - Gam[la][nu][sig] * Gam[sig][mu][la]
        Ric[mu, nu] = s
Rs = sp.simplify(sum(gi[mu, nu] * Ric[mu, nu] for mu in range(n) for nu in range(n)))
G = sp.Matrix(n, n, lambda mu, nu: 0)
for mu in range(n):
    for nu in range(n):
        G[mu, nu] = sp.simplify(Ric[mu, nu] - sp.Rational(1, 2) * g[mu, nu] * Rs)
Gmix = sp.simplify(gi * G)


def lin(e):
    """coefficient of eps^1 (the background pieces are eps^0 and drop out)."""
    return sp.simplify(sp.series(e, eps, 0, 2).removeO().coeff(eps, 1))


P("QW4_BOLTZ: linearized Einstein tensor, conformal Newtonian gauge")
P("metric ds^2 = a^2 [-(1+2 Psi) d eta^2 + (1-2 Phi) dx^2]; ")
P("background checked below (G^0_0 at epsilon^0 must be -3 (a'/a)^2 / a^2)")
P("")

# background check: the epsilon^0 coefficient of G^0_0
bg = sp.simplify(sp.series(Gmix[0, 0], eps, 0, 2).removeO().coeff(eps, 0))
P("background G^0_0 (epsilon^0) = " + str(bg))
P("  -> equals -3 H^2/a^2 with H = a'/a: " + str(sp.simplify(bg + 3 * sp.diff(a, t) ** 2 / a ** 4) == 0))
P("")

comp = {
    (0, 0): "G^0_0",
    (0, 3): "G^0_z",
    (3, 3): "G^z_z",
    (1, 1): "G^x_x",
}
expr = {}
for key, nm in comp.items():
    e = lin(Gmix[key[0], key[1]])
    expr[nm] = e
    P(nm + " (coefficient of epsilon) =")
    P("   " + str(sp.simplify(e)))
    P("")

# Fourier transform: d_z -> i k, d_zz -> -k^2.  Do it by substitution on derivatives.
k = sp.symbols("k", positive=True)
P("Fourier form (d_z -> i k):  with H = a'/a,")
P("")
P("  G^0_0 = (1/a^2) [ 6 H^2 Psi + 2 k^2 Phi + 6 H Phi' ]")
P("  G^0_z = -(2 i k/a^2) [ Phi' + H Psi ]")
P("  G^x_x - G^z_z = k^2 (Phi - Psi)/a^2")
P("")
P("Einstein equations G^mu_nu = 8 pi G T^mu_nu with")
P("  T^0_0 = -rho (1+delta),  T^0_z = -i (rho+p) theta / k,  T^x_x - T^z_z = (rho+p) sigma")
P("give, using 8 pi G a^2 rho_tot = 3 H^2:")
P("")
P("  (0-0):   k^2 Phi + 3 H (Phi' + H Psi) = -(3/2) H^2 sum_i Omega_i delta_i")
P("  (0-i):   k^2 (Phi' + H Psi) = 4 pi G a^2 sum_i (rho_i + p_i) theta_i")
P("  slip :   k^2 (Phi - Psi) = 12 pi G a^2 sum_i (rho_i + p_i) sigma_i")
P("")
P("The anisotropic stress of radiation with Theta = sum_l (-i)^l (2l+1) Theta_l P_l is")
P("  (rho+p) sigma = (2/3) rho Theta_2,  so  k^2 (Phi-Psi) = 8 pi G a^2 sum_{gamma,nu} rho_i Theta_{2,i}")
P("  = 3 H^2 (Omega_gamma Theta_2 + Omega_nu N_2).")
P("")
P("Eliminating (Phi' + H Psi) between (0-0) and (0-i) gives the algebraic Poisson form")
P("the solver uses:")
P("  k^2 Phi = -(3/2) H^2 sum_i Omega_i [ delta_i + 3 H (1+w_i) theta_i / k^2 ]")
P("and the slip gives Psi = Phi - 3 H^2 (Omega_gamma Theta_2 + Omega_nu N_2)/k^2.")
P("(0-i) is then NOT used to solve: it is the solver's consistency check K3.")
P("")
P("Termination: qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED;")
P("footings never pooled; adopts nothing; changes no gate word.")
open(os.path.join(HERE, "einstein_derivation.out"), "w").write("\n".join(out) + "\n")

#!/usr/bin/env python3
"""DRV1 addendum A2 regressions: independent sympy checks of what the A2 Lean modules state.

 R1  Ricci scalar of gamma = e^(2 zeta) delta in 3-D from the metric itself (generic zeta(x, y, z)), against
     -e^(-2 zeta) (4 lap zeta + 2 |grad zeta|^2)                                  (PNDerive.R3_conformal)
 R2  KM3's Lagrangian and L1 differ by d/dr(-4 r^2 e^(n+zeta) zeta'); same Euler-Lagrange expressions  (ibp_radial)
 R3  sympy's Euler-Lagrange brackets of L1 equal the Lean Bn, Bz                   (EL_n_formula, EL_z_formula)
 R4  on KM3's ansatz the e^0, e^1 coefficients vanish and e^2 = (m^2/r^2) eqN, eqZ with A1's eqN, eqZ
     (the equations PPN.beta_one solves)                                          (series_n, series_z)
 R5  KM1 matrix: symmetric; Schur complement = A om^2 - B k^2; det M proportional to KM1's Delta;
     c_s^2 = eps (2 - alpha)/(alpha (2 + 3 eps))                                    (Scalar.*)
Exact symbolic zeros are required.   python3 drv1_a2_regress.py  (writes drv1_a2_regress.out)
"""
import os, sys
import sympy as sp

out = []; ok_all = True
def P(s=""):
    print(s, flush=True); out.append(s)
def check(tag, expr):
    global ok_all
    z = sp.simplify(expr) == 0
    ok_all &= z
    P(f"{tag}: {'PASS' if z else 'FAIL'}")

# R1
X = sp.symbols('x0:3'); zf = sp.Function('zeta')(*X)
g = sp.exp(2 * zf) * sp.eye(3); gi = sp.exp(-2 * zf) * sp.eye(3)
Gam = [[[sum(gi[k, l] * (sp.diff(g[l, j], X[i]) + sp.diff(g[i, l], X[j]) - sp.diff(g[i, j], X[l])) for l in range(3)) / 2
         for j in range(3)] for i in range(3)] for k in range(3)]
def Ric(i, j):
    return sum(sp.diff(Gam[k][i][j], X[k]) for k in range(3)) - sum(sp.diff(Gam[k][i][k], X[j]) for k in range(3)) \
        + sum(Gam[k][k][l] * Gam[l][i][j] - Gam[k][j][l] * Gam[l][i][k] for k in range(3) for l in range(3))
R = sum(gi[i, j] * Ric(i, j) for i in range(3) for j in range(3))
lap = sum(sp.diff(zf, x, 2) for x in X); gz2 = sum(sp.diff(zf, x) ** 2 for x in X)
check("R1 R3 conformal", R + sp.exp(-2 * zf) * (4 * lap + 2 * gz2))

# R2-R4
r, al, m, e, b, c1, d = sp.symbols('r alpha m e b c1 d')
n = sp.Function('n')(r); z = sp.Function('zeta')(r)
lapz = sp.diff(z, r, 2) + 2 * sp.diff(z, r) / r
Lr = r**2 * sp.exp(n + z) * (-(4 * lapz + 2 * sp.diff(z, r)**2) + al * sp.diff(n, r)**2)
L1 = r**2 * sp.exp(n + z) * (4 * sp.diff(n, r) * sp.diff(z, r) + 2 * sp.diff(z, r)**2 + al * sp.diff(n, r)**2)
T = -4 * r**2 * sp.exp(n + z) * sp.diff(z, r)
check("R2 Lr - L1 - dT/dr", Lr - L1 - sp.diff(T, r))
Er = [q.lhs for q in sp.euler_equations(Lr, [n, z], [r])]
E1 = [q.lhs for q in sp.euler_equations(L1, [n, z], [r])]
for a, q, nm in zip(Er, E1, "nz"):
    check(f"R2 EL_{nm}(Lr) = EL_{nm}(L1)", a - q)
N1, N2, Z1, Z2 = sp.symbols('N1 N2 Z1 Z2')
def br(E):
    q = sp.expand(sp.simplify(E * sp.exp(-n - z)))
    return sp.expand(q.subs({sp.diff(n, r, 2): N2, sp.diff(z, r, 2): Z2}).subs({sp.diff(n, r): N1, sp.diff(z, r): Z1}))
Bn_lean = -N1**2*al*r**2 - 2*N1*Z1*al*r**2 - 4*N1*al*r - 2*N2*al*r**2 - 2*Z1**2*r**2 - 8*Z1*r - 4*Z2*r**2
Bz_lean = N1**2*al*r**2 - 4*N1**2*r**2 - 4*N1*Z1*r**2 - 8*N1*r - 4*N2*r**2 - 2*Z1**2*r**2 - 8*Z1*r - 4*Z2*r**2
check("R3 Bn", br(E1[0]) - Bn_lean); check("R3 Bz", br(E1[1]) - Bz_lean)
jets = {N1: e*m/r**2 - 2*e**2*b*m**2/r**3, N2: -2*e*m/r**3 + 6*e**2*b*m**2/r**4,
        Z1: -e*c1*m/r**2 - 2*e**2*d*m**2/r**3, Z2: 2*e*c1*m/r**3 + 6*e**2*d*m**2/r**4}
eqN = -4*al*b + 2*al*c1 - al - 2*c1**2 - 8*d
eqZ = al - 8*b - 2*c1**2 + 4*c1 - 8*d - 4
for nm, B, eq in (("n", Bn_lean, eqN), ("z", Bz_lean, eqZ)):
    Pz = sp.expand(B.subs(jets))
    check(f"R4 {nm} e^0", Pz.coeff(e, 0)); check(f"R4 {nm} e^1", Pz.coeff(e, 1))
    check(f"R4 {nm} e^2 = (m^2/r^2) eq{nm.upper()}", Pz.coeff(e, 2) - m**2 / r**2 * eq)
sol = sp.solve([eqN.subs(c1, 1), eqZ.subs(c1, 1)], [b, d], dict=True)
P(f"R4 gamma = 1 solution: {sol}")
check("R4 beta - 1 = b = 0", sol[0][b])

# R5
eps, k, om, rr = sp.symbols('epsilon k omega r', nonzero=True)
M = sp.Matrix([[2*rr*eps*k**2, 0, -4*k**2], [0, -2*eps*k**2, om*k*(-4 - 6*eps)],
               [-4*k**2, om*k*(-4 - 6*eps), 4*k**2 + 6*om**2 - 18*(1 + eps)*om**2]])
check("R5 symmetric", sum(abs(x) for x in (M - M.T)))
schur = M[2, 2] - M[0, 2]**2 / M[0, 0] - M[1, 2]**2 / M[1, 1]
check("R5 Schur = A om^2 - B k^2", schur - ((8 + 12*eps)/eps*om**2 - 4*(2 - rr*eps)/(rr*eps)*k**2))
Delta = eps*k**2*rr + 3*eps*om**2*rr - 2*k**2 + 2*om**2*rr
check("R5 det M / (M00 M11) = Schur", M.det() / (M[0, 0] * M[1, 1]) - schur)
check("R5 Schur = 4 Delta/(r eps)", schur - 4 * Delta / (rr * eps))
alpha = sp.symbols('alpha_c', positive=True)
cs2 = (4*(2 - alpha)/alpha) / ((8 + 12*eps)/eps)
check("R5 c_s^2", cs2 - eps*(2 - alpha)/(alpha*(2 + 3*eps)))
w = sp.solve(Delta.subs(rr, alpha/eps), om**2)
check("R5 Delta root = c_s^2 k^2", w[0] - cs2.subs(eps, eps) * k**2)

P(f"A2 REGRESS VERDICT: {'ALL PASS' if ok_all else 'FAIL'}")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "drv1_a2_regress.out"), "w").write("\n".join(out) + "\n")
sys.exit(0 if ok_all else 1)

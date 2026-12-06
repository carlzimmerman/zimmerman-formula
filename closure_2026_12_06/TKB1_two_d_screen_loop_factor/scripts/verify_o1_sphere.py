"""TKB1 O1: does the 2-D loop factor 1/(4 pi) cancel against the horizon sphere's 4 pi? Net pi-weight of
X = a0^2/(c^4 Lambda) for spherical, planar, hemispherical and rule-fixed screens (FROZEN_CRITERIA.md section 2).

Run: python3 verify_o1_sphere.py   (--mutate plants an error and must exit non-zero)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sympy as sp
from tkb1_common import pi, MUTATE, check, finish, pi_weight, kappa_from_X, known_answers

known_answers()

X, N, n, alpha, r, l = sp.symbols("X N n alpha r l", positive=True)
Lam = sp.Integer(1)            # units Lambda = 1; then c^2/a0 = L0 = 1/sqrt(X)
R2 = 3 / Lam                   # de Sitter radius^2
L02 = 1 / X                    # L0^2 = c^4/a0^2 = 1/(X Lambda)

print("\nO1 exact S^2 spectrum: eigenvalues l(l+1)/R^2, degeneracy 2l+1")
# exact count up to and including level l: sum_{j<=l}(2j+1) = (l+1)^2 -- pi-free, rational in l
j = sp.symbols("j", integer=True, nonnegative=True)
cnt = sp.summation(2 * j + 1, (j, 0, l))
check("exact S^2 count to level l is (l+1)^2 (pi-free)", sp.simplify(cnt - (l + 1) ** 2) == 0, str(sp.factor(cnt)))
# heat trace leading term: A/(4 pi t) with A = 4 pi R^2 -> R^2/t
A = 4 * pi * sp.Symbol("R") ** 2
lead = sp.simplify(A / (4 * pi))
check("leading heat-kernel term A/(4 pi t) = R^2/t (pi-free)", pi_weight(lead)[0] == 0, str(lead))

rows = []


def row(label, Xsol, note):
    w, q, kind = pi_weight(Xsol)
    rows.append((label, Xsol, w, kind, note))


# (a) spherical horizon screen (radius R); a0 must enter through the cut-off wavenumber k
for kname, k2 in [("k = a0/c^2", X * Lam), ("k = 2 pi a0/c^2", 4 * pi**2 * X * Lam)]:
    # Weyl: N = A k^2/(4 pi) = R^2 k^2 ; exact threshold: R^2 k^2 = l(l+1)
    Xw = sp.solve(sp.Eq(R2 * k2, N), X)[0]
    Xt = sp.solve(sp.Eq(R2 * k2, l * (l + 1)), X)[0]
    row(f"(a) horizon sphere, {kname}, Weyl", Xw, "N modes")
    row(f"(a) horizon sphere, {kname}, exact threshold", Xt, "level l enters")
# (a') sphere of radius L0, k = sqrt(alpha Lambda), alpha rational
Xs = sp.solve(sp.Eq(L02 * alpha * Lam, N), X)[0]
row("(a') sphere of radius L0, k^2 = alpha Lambda, Weyl", Xs, "")
# (b) planar square of side L0, k^2 = alpha Lambda
Xb = sp.solve(sp.Eq(L02 * alpha * Lam / (4 * pi), N), X)[0]
row("(b) square side L0, Weyl (area term)", Xb, "")
XbD = sp.solve(sp.Eq((pi**2 * X) * r, alpha * Lam), X)[0]       # Dirichlet: k^2 = (pi/L0)^2 (m^2+n^2)
row("(b) square side L0, exact Dirichlet threshold m^2+n^2 = r", XbD, "")
XbP = sp.solve(sp.Eq((4 * pi**2 * X) * r, alpha * Lam), X)[0]   # periodic: k^2 = (2 pi/L0)^2 (m^2+n^2)
row("(b) torus side L0, exact periodic threshold m^2+n^2 = r", XbP, "")
# (c) hemisphere of radius R (equator Dirichlet: degeneracy l; Neumann: l+1), k = a0/c^2
hemi = sp.summation(j, (j, 0, l)) if not MUTATE else sp.summation(j, (j, 0, l)) * pi  # mutation: plant a pi
Xc = sp.solve(sp.Eq(2 * pi * R2 * X * Lam / (4 * pi), N), X)[0]
row("(c) hemisphere radius R, k = a0/c^2, Weyl", Xc, "N = R^2 k^2 / 2")
check("(c) exact hemisphere count to level l is l(l+1)/2 (pi-free)", pi_weight(sp.simplify(hemi))[0] == 0, str(sp.simplify(hemi)))
# (d) screens whose area is fixed by another rule
Xd1 = sp.solve(sp.Eq(L02, n * 4 * pi * R2), X)[0]
row("(d) area rule L0^2 = n A_dS (EQN1 area form, no counting)", Xd1, "the published postulate's menu")
Xd2 = sp.solve(sp.Eq(pi * L02 * alpha * Lam / (4 * pi), N), X)[0]
row("(d) disc of radius L0, k^2 = alpha Lambda, Weyl", Xd2, "")
Xd3 = sp.solve(sp.Eq(pi * R2 * X * Lam / (4 * pi), N), X)[0]
row("(d) disc of radius R, k = a0/c^2, Weyl", Xd3, "")
Xd4 = sp.solve(sp.Eq(R2 * X * Lam / (4 * pi), N), X)[0]
row("(d) square of side R, k = a0/c^2, Weyl", Xd4, "")
Xd5 = sp.solve(sp.Eq(n * 4 * pi * R2 * X * Lam / (4 * pi), N), X)[0]
row("(d) area n A_dS, k = a0/c^2, Weyl", Xd5, "")

print("\nNet pi-weight of X (kappa = 1/2 needs X = 1/(32 pi): weight -1)")
for lab, Xsol, w, kind, note in rows:
    print(f"  wt={str(w):>3}  {kind:9s}  X = {str(Xsol):28s} {lab}" + (f"  [{note}]" if note else ""))

w = {lab: wt for lab, _, wt, _, _ in rows}
check("O1(a) horizon sphere: weight 0 (Weyl and exact, k = a0/c^2)",
      w["(a) horizon sphere, k = a0/c^2, Weyl"] == 0 and w["(a) horizon sphere, k = a0/c^2, exact threshold"] == 0)
check("O1(a) horizon sphere with k = 2 pi a0/c^2: weight -2 (even)", w["(a) horizon sphere, k = 2 pi a0/c^2, Weyl"] == -2)
check("O1(b) square of side L0: Weyl weight -1", w["(b) square side L0, Weyl (area term)"] == -1)
check("O1(b) square/torus exact thresholds: weight -2",
      w["(b) square side L0, exact Dirichlet threshold m^2+n^2 = r"] == -2 and w["(b) torus side L0, exact periodic threshold m^2+n^2 = r"] == -2)
check("O1(c) hemisphere: weight 0", w["(c) hemisphere radius R, k = a0/c^2, Weyl"] == 0)
check("O1(d) disc radius L0 / disc radius R: weight 0",
      w["(d) disc of radius L0, k^2 = alpha Lambda, Weyl"] == 0 and w["(d) disc of radius R, k = a0/c^2, Weyl"] == 0)
check("O1(d) EQN1 area rule: weight -1 (the postulate's own pi)", w["(d) area rule L0^2 = n A_dS (EQN1 area form, no counting)"] == -1)
check("O1(d) square of side R: weight +1", w["(d) square of side R, k = a0/c^2, Weyl"] == 1)

print("\nkappa for the weight -1 rows:")
print("  (b) Weyl square:", sp.simplify(kappa_from_X(Xb)), "   (d) EQN1 area rule:", sp.simplify(kappa_from_X(Xd1)))
finish()

"""ELAST-070: the energy matrix of strain and motion with a cross term. python3 -B ELAST-070.py"""
import sympy as sp
r, c, V, ut, ux, S, C = sp.symbols("rho c V u_t u_x S C", real=True)
w = sp.symbols("w")
print("A. Any lossless medium with a cross term: L = rho u_t^2/2 + S u_t u_x - C u_x^2/2")
L = r * ut ** 2 / 2 + S * ut * ux - C * ux ** 2 / 2
H = sp.expand(ut * sp.diff(L, ut) - L)
print("   conserved energy u_t dL/du_t - L =", H, "  <- S has dropped out: energy sets no bound on S")
sp_ = sp.solve(r * w ** 2 - 2 * S * w - C, w)      # u(x - w t): rho w^2 - 2 S w - C = 0
print("   wave speeds:", sp_, "  product:", sp.simplify(sp_[0] * sp_[1]), "  <- one-way needs C <= 0, whatever S is\n")
print("B. A plain wave of speed c in space that flows with speed V")
L = sp.expand(r * ((ut + V * ux) ** 2 - c ** 2 * ux ** 2) / 2)
rr, SS, CC = sp.diff(L, ut, 2), sp.diff(L, ut, ux), -sp.diff(L, ux, 2)
print("   inertia", rr, "  cross", SS, "  stiffness", sp.factor(CC), "  stiffness at rest", CC.subs(V, 0))
q = sp.simplify(SS ** 2 / (CC.subs(V, 0) * rr)); print("   cross^2/(stiffness at rest x inertia) =", q, "  <- 1 at V = c, for ANY rho, any strength")
print("   falling along with the flow V = 0 there and the cross term is", SS.subs(V, 0), "\n")
print("C. Vacuum: pressure = -energy, seen by someone moving with speed b (units c = 1)")
e, p, b = sp.symbols("e p b"); g2 = 1 / (1 - b ** 2)
mom = sp.factor((e + p) * g2 * b); print("   momentum density =", mom, "; for p = -e:", mom.subs(p, -e), " so inertia 0; matrix [[C, S], [S, 0]] has determinant", sp.Matrix([[C, S], [S, 0]]).det(), "-> S = 0\n")
print("D. If the row's own assignments are forced: cross c a0/(4 pi G), stiffness c^4/(X G), inertia rho_DE -> kappa = 4 pi/sqrt(X)")
a0, G, X, k = sp.symbols("a0 G X kappa", positive=True); cp = sp.symbols("c", positive=True)
sol = sp.solve(sp.Eq((cp * a0 / (4 * sp.pi * G)) ** 2, cp ** 4 / (X * G) * a0 ** 2 / (k ** 2 * cp ** 2 * G)), k)
print("   solved:", sol)
for nm, x in (("1", 1), ("4 pi", 4 * sp.pi), ("8 pi", 8 * sp.pi), ("16 pi", 16 * sp.pi), ("32 pi", 32 * sp.pi), ("64 pi", 64 * sp.pi)):
    print(f"   X = {nm:6s} kappa = {float(4*sp.pi/sp.sqrt(x)):.3f}")
print("   The answer is the choice of X. In the action the flux lies in the slice, so its true cross term with motion is 0.\n")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")

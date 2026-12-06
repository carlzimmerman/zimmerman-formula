# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA6 D1: the pasted chi_W operator, box chi_W = sqrt(C^2 + eps^2) - eps, a0 -> a0 (1 + beta (|chi_W|/chi_0)^q).
(a) sympy: C^2 of the static weak field ds^2 = -(1+2 e Phi) dt^2 + (1-2 e Psi) dl^2 at O(e^2), Psi = Phi;
    compare with the paste's (16/3)(Phi'' - Phi'/r)^2 (c = 1) and the point mass 48 G^2 M^2 / r^6.
(b) spherical static solution with |C| >> eps: chi'(r) from Gauss; dependence on the inner radius r_s.
(c) |chi| / (|Phi|/c^2) at stated dwarf / Milky Way / cluster settings; radius where |C| = eps (eps = Lambda).
(d) FLRW: C = 0; the source at linear order with and without eps.  --twin uses Psi = -Phi (must break the identity)."""
import sys, math, json
import sympy as sp
TWIN = "--twin" in sys.argv; OUT = []
def P(s=""): print(s); OUT.append(str(s))
P("PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.")
t, r, th, ph, e = sp.symbols("t r theta phi epsilon", positive=True); X = [t, r, th, ph]
Phi = sp.Function("Phi")(r); Psi = -Phi if TWIN else Phi
g = sp.diag(-(1 + 2 * e * Phi), (1 - 2 * e * Psi), (1 - 2 * e * Psi) * r**2, (1 - 2 * e * Psi) * r**2 * sp.sin(th)**2)
gi = sp.simplify(g.inv()); n = 4
Gam = [[[sp.simplify(sum(gi[i, l] * (sp.diff(g[l, j], X[k]) + sp.diff(g[l, k], X[j]) - sp.diff(g[j, k], X[l])) for l in range(n)) / 2)
         for k in range(n)] for j in range(n)] for i in range(n)]
def Riem(i, j, k, l):
    return sp.diff(Gam[i][j][l], X[k]) - sp.diff(Gam[i][j][k], X[l]) + sum(Gam[i][k][m] * Gam[m][j][l] - Gam[i][l][m] * Gam[m][j][k] for m in range(n))
Rup = [[[[Riem(i, j, k, l) for l in range(n)] for k in range(n)] for j in range(n)] for i in range(n)]
Rd = [[[[sum(g[i, m] * Rup[m][j][k][l] for m in range(n)) for l in range(n)] for k in range(n)] for j in range(n)] for i in range(n)]
Ric = [[sum(Rup[i][j][i][l] for i in range(n)) for l in range(n)] for j in range(n)]
Rs = sum(gi[j, l] * Ric[j][l] for j in range(n) for l in range(n))
def W(i, j, k, l):
    return (Rd[i][j][k][l] - (g[i, k] * Ric[l][j] - g[i, l] * Ric[k][j] - g[j, k] * Ric[l][i] + g[j, l] * Ric[k][i]) / 2
            + Rs * (g[i, k] * g[l, j] - g[i, l] * g[k, j]) / 6)
Wd = {}
for i in range(n):
    for j in range(n):
        for k in range(n):
            for l in range(n):
                w = sp.series(W(i, j, k, l), e, 0, 2).removeO()
                if w != 0: Wd[(i, j, k, l)] = sp.simplify(w)
C2 = 0
for (i, j, k, l), w in Wd.items():
    C2 += w * Wd[(i, j, k, l)] * gi[i, i] * gi[j, j] * gi[k, k] * gi[l, l]   # diagonal metric
C2 = sp.simplify(sp.series(sp.expand(C2), e, 0, 3).removeO() / e**2)
paste = sp.Rational(16, 3) * (sp.diff(Phi, r, 2) - sp.diff(Phi, r) / r)**2
diff = sp.simplify(C2 - paste)
P(f"(a) C^2 at O(e^2) = {sp.factor(C2)}; paste's (16/3)(Phi'' - Phi'/r)^2 minus it = {diff} -> {'IDENTITY HOLDS' if diff == 0 else 'IDENTITY FAILS'}")
GM = sp.symbols("GM", positive=True)
pm = sp.simplify(C2.subs(Phi, -GM / r).doit())
P(f"    point mass Phi = -GM/r: C^2 = {pm} (paste: 48 G^2 M^2 / (c^4 r^6))")
RES = dict(identity_holds=bool(diff == 0), point_mass=str(pm))
# (b) |C| = sqrt(48) GM / r^3; static: lap chi = |C|  (sign convention of box on a static field: box = +lap)
rs, rr = sp.symbols("r_s rr", positive=True)
dchi = sp.integrate(rr**2 * sp.sqrt(48) * GM / rr**3, (rr, rs, r)) / r**2
chi = sp.integrate(dchi.subs(r, rr), (rr, r, sp.oo))   # chi(inf) = 0, chi(r) = -int_r^inf chi' dr
chi = sp.simplify(-chi)
P(f"(b) with the source outside r_s only: chi'(r) = {sp.simplify(dchi)};  chi(r) = {chi}")
P("    chi(r) / (Phi(r) = -GM/r) = " + str(sp.simplify(chi / (-GM / r))) + "  : depth |Phi| times 4 sqrt(3) (1 + ln(r / r_s)); r_s (where the source starts) is not fixed by the operator")
RES["chi_over_depth"] = str(sp.simplify(chi / (-GM / r)))
# (c) numbers
c = 299792458.0; G = 6.67430e-11; MS = 1.98847e30; KPC = 3.0856775814913673e19; LAM = 1.1056e-52
cases = [("dwarf", 1e8, 1.0, 0.3), ("Milky-Way-like", 6e10, 30.0, 3.0), ("cluster", 1e14, 1000.0, 50.0)]
for name, M, rk, rsk in cases:
    ratio = 4 * math.sqrt(3) * (1 + math.log(rk / rsk)); depth = G * M * MS / (rk * KPC) / c**2
    rL = (math.sqrt(48) * G * M * MS / c**2 / LAM) ** (1 / 3) / KPC
    P(f"(c) {name}: M {M:.0e} Msun, r {rk} kpc, inner radius r_s {rsk} kpc (stated): |Phi|/c^2 {depth:.2e}, |chi| {ratio*depth:.2e}, |chi| / depth {ratio:.1f}; "
      f"r_s x 0.1 -> {4*math.sqrt(3)*(1+math.log(rk/(0.1*rsk))):.1f}; |C| = Lambda at r = {rL:.0f} kpc")
    RES[name] = dict(depth=depth, chi=ratio * depth, ratio=ratio, r_C_eq_Lambda_kpc=rL)
# (d) FLRW and linear order
dC = sp.symbols("deltaC", real=True); eps = sp.symbols("eps", positive=True)
src = sp.sqrt(dC**2 + eps**2) - eps
P(f"(d) FLRW: C = 0 so the source sqrt(0 + eps^2) - eps = {src.subs(dC, 0)}: background untouched (and chi = const is a solution).")
P(f"    linear order with eps > 0: source = {sp.series(src, dC, 0, 4).removeO()} : second order in delta C, so chi is not sourced at linear order.")
P(f"    eps = 0: source = |delta C| = {sp.sqrt(dC**2)}: first order, not differentiable at delta C = 0 (d/d deltaC = sign); linear perturbation theory does not exist")
json.dump(RES, open("weyl_chi_TWIN.json" if TWIN else "weyl_chi.json", "w"), indent=1)
open("weyl_chi_TWIN.out" if TWIN else "weyl_chi.out", "w").write("\n".join(OUT) + "\n")

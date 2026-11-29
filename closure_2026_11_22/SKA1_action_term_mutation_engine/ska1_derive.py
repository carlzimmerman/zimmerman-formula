#!/usr/bin/env python3
"""SKA1 symbolic checks (FROZEN_CRITERIA.md section 5, reported beside the word).
(1) R1 = w(s_h + s_d) - w(s_d) satisfies G4, G2 and the held equilibrium on the baryons alone exactly.
(2) Uniqueness: any e(s_h, s_d) with G2, G4 and the exact baryon-only law (no y dependence) equals R1.
(3) Edge lemma: for ANY smooth e(s_h, s_d, y) with G2 (e(0, s_d, y) = 0), e_dd(0, s_d, y) = 0, so the Hessian determinant
    at the held edge is -e_hd(0, s_d, y)^2 <= 0; the exact law needs e_hd = d(y + s_h + s_d)/ds_d along equilibrium ...
    evaluated: for R1, e_hd(0, s_d) = w''(s_d) >= 1.
Units a0 = 1. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import sympy as sp, json, os
sh, sd, y, sig = sp.symbols("s_h s_d y sigma", nonnegative=True)
w = lambda s: -s - sp.log(1 - s)
L = []
R1 = w(sh + sd) - w(sd)
L.append(f"(1) G4: R1(s_h,0) - w(s_h) = {sp.simplify(R1.subs(sd, 0) - w(sh))}")
L.append(f"    G2: R1(0,s_d) = {sp.simplify(R1.subs(sh, 0))}; dR1/ds_d at s_h=0 = {sp.simplify(sp.diff(R1, sd).subs(sh, 0))}")
eh = sp.diff(R1, sh)
# law: sigma = s_h + s_d obeys sigma^2 + sigma y - y = 0  <=>  y = sigma^2/(1-sigma)
ylaw = sig**2 / (1 - sig)
res = sp.simplify((eh - (y + sh + sd)).subs(sh, sig - sd).subs(y, ylaw))
L.append(f"    held equilibrium residual on the law (sigma = s_h + s_d, y = y_law(sigma)): {res}  -> baryon-only law EXACT for any s_d")
# (2) uniqueness: e_h must equal w'(s_h + s_d) everywhere (argument in RESULT); G2 then fixes the s_d-only part
f = sp.Function("f")
e_gen = w(sh + sd) + f(sd)
g2 = sp.diff(e_gen, sd).subs(sh, 0)
L.append(f"(2) e = w(s_h+s_d) + f(s_d); G2 needs d e/d s_d at s_h=0 = 0: {sp.simplify(g2)} = 0 -> f' = -w'(s_d) -> f = -w(s_d) (+ const, set by G2): e = R1 uniquely")
# (3) Hessian of R1
H = sp.hessian(R1, (sh, sd))
det = sp.simplify(H.det())
L.append(f"(3) Hessian of R1: e_hh = {sp.simplify(H[0,0])}, e_hd = {sp.simplify(H[0,1])}, e_dd = {sp.simplify(H[1,1])}")
L.append(f"    det = {sp.factor(det)}  (< 0 for all 0 < s_h + s_d < 1, s_d >= 0) -> G3 FAILS everywhere for R1")
L.append(f"    relative displacement direction (1,-1): e_hh - 2 e_hd + e_dd = {sp.simplify(H[0,0] - 2*H[0,1] + H[1,1])}")
# general edge lemma
eg = sp.Function("e")(sh, sd, y)
L.append("    general edge lemma: G2 gives e(0,s_d,y) = 0 for all s_d, so e_dd(0,s_d,y) = 0 and det(0) = -e_hd(0,s_d,y)^2.")
L.append("    The exact law at the held edge needs e_hd(0, s_d, y) = d/ds_d [y + s_h + s_d] + d/ds_d[shift of the root] ... for R1 it is w''(s_d) >= 1;")
L.append("    any e with e_hd(0, s_d, y) != 0 at an edge carrying dust is not positive definite there. Positivity at the edge needs")
L.append("    e_hd(0, s_d, y) = 0, i.e. the held push does not feel the dust to first order at the edge, while G1 needs it to feel it.")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ska1_derive.out"), "w").write("\n".join(L) + "\n")
print("\n".join(L))

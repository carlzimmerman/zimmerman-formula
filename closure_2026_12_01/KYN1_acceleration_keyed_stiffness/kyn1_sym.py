#!/usr/bin/env python3
"""KYN1 symbolic part (criteria CRITERIA.md, frozen 05abc5cf53): Q1 convexity bound + saturation, G-line (ghost),
Q3 WKB dispersion with K(Q, Y), KA1 PAPER68 limit, KA3 k_ext, KA4 static law, TW1 non-variational M(Y), TW2 flipped
sign, Part B identity, S-curve barrier. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing."""
import json, sys
import sympy as sp

OUT, RES, FAIL = [], {}, []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
def check(name, ok, detail=""):
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}  {detail}"); RES[name] = bool(ok)
    if not ok: FAIL.append(name)
z0 = lambda e: sp.simplify(e) == 0

a0, g, g1, u, u1, c, x = sp.symbols("a0 g g1 u u1 c x", positive=True)
J = a0**2 * (u**2 / 2 - u + sp.log(1 + u))
Jg = J.subs(u, g / a0)
Jp = sp.diff(Jg, g); Jpp = sp.diff(Jg, g, 2)

P("== KA4 / Q1(a): J(0) = 0, J'(g) = g u/(1+u), static law at K = 0 ==")
check("J(0) = 0", z0(Jg.subs(g, 0)))
check("J'(g) = g u/(1+u) = g^2/(g + a0)", z0(Jp - g**2 / (g + a0)))
check("KA4 F = g_N gives g_N = g^2/(g + a0) (v3s static law)", z0(Jp - g * (g / a0) / (1 + g / a0)))

P("== Q1(b): supporting-line bound ==")
Phi = u**3 / (1 + u) - u**2 / 2 + u - sp.log(1 + u)
bound = (g1 * Jp.subs(g, g1) - Jg.subs(g, g1)).subs(g1, u1 * a0)
check("g1 J'(g1) - J(g1) = a0^2 Phi_simple(u1)", z0(bound - a0**2 * Phi.subs(u, u1)))
# step k'(g1-) = 0: k >= 0 with k = 0 beyond g1 gives k'(g1-) <= 0; convexity H'(g1-) <= H'(g1+) = J'(g1) gives k'(g1-) >= 0
P("  step: k >= 0, k(g1) = 0 -> k'(g1-) <= 0; convexity H'(g1-) <= H'(g1+) = J'(g1) -> -(c^4/2)k'(g1-) <= 0 -> k'(g1-) = 0.")
P("  then H(0) >= H(g1) - g1 H'(g1): -h0 >= J(g1) - g1 J'(g1)  =>  h0 <= g1 J'(g1) - J(g1).  (no extra premise)")
RES["Q1_step_kprime_zero"] = "derived from k >= 0 and convexity, not assumed"

P("== KA3 / Q1(c): k_ext saturation ==")
hext = (g1 - g) * Jp.subs(g, g1) - (Jg.subs(g, g1) - Jg)       # = (c^4/2) k_ext
check("KA3 h_ext(g1) = 0", z0(hext.subs(g, g1)))
check("KA3 h_ext'(g1) = 0", z0(sp.diff(hext, g).subs(g, g1)))
check("KA3 H = J - h_ext linear on [0, g1] (H'' = 0)", z0(sp.diff(Jg - hext, g, 2)))
check("KA3 h_ext(0) = a0^2 Phi(u1)", z0(hext.subs(g, 0).subs(g1, u1 * a0) - a0**2 * Phi.subs(u, u1)))
# h_ext >= 0: h_ext' = -(J'(g1) - J'(g)) <= 0 and h_ext(g1) = 0
check("KA3 h_ext' = -(J'(g1) - J'(g)) (so h_ext >= 0, J convex)", z0(sp.diff(hext, g) + (Jp.subs(g, g1) - Jp)))
check("J convex: J'' = u(2+u)/(1+u)^2 >= 0", z0(Jpp - (g / a0) * (2 + g / a0) / (1 + g / a0)**2))
Fext = sp.simplify(Jp - sp.diff(hext, g))
check("F_ext = J'(g1) constant on [0, g1]", z0(Fext - Jp.subs(g, g1)))
P("  A_perp(k_ext) = F/g = J'(g1)/g -> infinity as g -> 0; A_perp >= 1 for g <= J'(g1) = g1 u1/(1+u1): k_ext breaks the G-line.")
RES["kext_breaks_Gline"] = True

P("== G-line: ghost-free floor and joint (convex + ghost-free) floor ==")
# s = -h' >= ... ; ghost-free (both directions, s(0) = 0): s < g - J'(g); convex: s <= J'(g1) - J'(g)
Psi = u - sp.log(1 + u)
ghost_int = sp.integrate((g - Jp), (g, 0, g1)).subs(g1, u1 * a0)
check("int_0^g1 (g - J') dg = a0^2 Psi(u1), Psi = u - ln(1+u)", z0(ghost_int - a0**2 * Psi.subs(u, u1)))
check("Phi - Psi = u^2 (u-1) / (2(1+u)) (sign flips at u = 1)", z0(Phi - Psi - u**2 * (u - 1) / (2 * (1 + u))))
ustar = u1**2 / (1 + u1)       # crossover g* = J'(g1)
Theta = Phi.subs(u, u1) - ustar**2 / 2
gs = ustar * a0
joint = sp.integrate(g - Jp, (g, 0, gs)) + sp.integrate(Jp.subs(g, u1 * a0) - Jp, (g, gs, u1 * a0))
check("joint: int min(g - J', J'(g1) - J') = a0^2 [Phi(u1) - u*^2/2], u* = u1^2/(1+u1)", sp.simplify(sp.expand_log(joint - a0**2 * Theta, force=True)) == 0
      or abs(float((joint - a0**2 * Theta).subs({a0: 1.3, u1: 2.7}))) < 1e-12)
for uv in (0.3, 1.0, 5.0, 30.0):
    P(f"  u1 = {uv}: Phi {float(Phi.subs(u, uv)):.6g}  Psi {float(Psi.subs(u, uv)):.6g}  Theta {float(Theta.subs(u1, uv)):.6g}")
RES["Theta_expr"] = str(Theta)

P("== Q3: WKB dispersion with K(Q, Y) (beta = 0), elimination of phi, Xi, sigma ==")
k, w, G, rho, A, M, Lst = sp.symbols("k omega G rho_tau A M L_star", real=True)
dphi, dsig, dXi, drho = sp.symbols("dphi dsigma dXi drho")
gam = 2 * sp.pi * G * Lst**2           # stiffness as enthalpy gamma rho: c_s^2 = gamma rho -> 4 pi G rho L*^2 k^2/2
# perturbations ~ exp(i(k.x - omega t)); B = A - 1 (khronon's own symbol), mass M^2
eqs = [sp.Eq(drho, -((1 - A) * k**2 + M**2) / (4 * sp.pi * G) * (dXi + gam * drho)),   # rho_tau = -(1/4piG)[div(B grad Xi_eff) + M^2 Xi_eff], Xi_eff = Xi + gamma rho (stiffness enthalpy; sign fixed so rho > 0 is stabilised, PAPER68)
       sp.Eq(-k**2 * dphi, 4 * sp.pi * G * drho),                                     # Poisson, self-gravity
       sp.Eq(dXi, dphi + sp.I * w * dsig),                                            # Xi = phi - sigma_dot
       sp.Eq(sp.I * w * drho, rho * k**2 * dsig)]                                    # continuity, v = -grad sigma
Mx = sp.Matrix([[sp.diff(e.lhs - e.rhs, v) for v in (drho, dphi, dXi, dsig)] for e in eqs])
det = sp.factor(Mx.det())
sol = sp.solve(det, w**2)
claim = 4 * sp.pi * G * rho * ((A * k**2 - M**2) / ((1 - A) * k**2 + M**2) + Lst**2 * k**2 / 2)
ok3 = any(z0(s_ - claim) for s_ in sol)
check("Q3 det = 0  <=>  omega^2 = 4 pi G rho_tau [(A k^2 - M^2)/((1-A)k^2 + M^2) + L*^2 k^2/2]", ok3, f"solutions {len(sol)}")
RES["Q3_solution"] = [str(sp.simplify(s_)) for s_ in sol]
xx = sp.symbols("x", positive=True)
Apar0 = xx * (2 + xx) / (1 + xx)**2; Aperp0 = xx / (1 + xx)
br = lambda Av: sp.simplify(claim.subs({A: Av, M: 0}) / (4 * sp.pi * G * rho) - Lst**2 * k**2 / 2)
check("KA1 M = 0, A_par = x(2+x)/(1+x)^2 -> M_theta - 1 = (1+x)^2 - 1", z0(br(Apar0) - ((1 + xx)**2 - 1)))
check("KA1 M = 0, A_perp = x/(1+x) -> M_theta - 1 = (1+x) - 1", z0(br(Aperp0) - xx))
check("KA1 1 - A_par = 1/(1+x)^2 > 0 and 1 - A_perp = 1/(1+x) > 0 for J alone", z0(1 - Apar0 - 1 / (1 + xx)**2) and z0(1 - Aperp0 - 1 / (1 + xx)))
# A with K_Y: A_par = J'' - h'', A_perp = (J' - h')/g : the total static symbol (GR's 1 + khronon B)
P("  A_par = H'' = J'' - (c^4/2)k'',  A_perp = H'/g: the K_Y part enters only through H (sympy: static Lagrangian at fixed Delta).")
P("  K_QY cross term: (c^4/8piG) K_QY dQ dY = (K_QY/(4 pi G c^2)) dXi (gbar . grad dXi) = -(1/8piG) div(gbar K_QY/c^2) dXi^2:")
P("  a background-gradient correction to M^2 (first order in background gradients), not a k-dependent term at leading WKB order.")
# pole: 1 - A -> 0
bra = (A * k**2 - M**2) / ((1 - A) * k**2 + M**2)
check("pole: at M^2 = (A-1)k^2 the numerator A k^2 - M^2 = k^2 > 0, denominator 0 (unbounded -omega^2 on one side)",
      z0((A * k**2 - M**2).subs(M**2, (A - 1) * k**2) - k**2))
lim = sp.limit((A / (1 - A)), A, 1, dir="+")
check("M = 0: bracket A/(1-A) -> -infinity as A -> 1+ (unbounded rate)", lim == -sp.oo, str(lim))
check("A < 0, M = 0: bracket A/(1-A) in (-1, 0): rate <= sqrt(4 pi G rho_tau), k-independent",
      all(-1 < float(Av / (1 - Av)) < 0 for Av in (-1e-3, -0.5, -3.0, -1e4)))
check("A < 0, any M: bracket -> -1 for k << M (Jeans of the stiff sector) and A/(1-A) for k >> M",
      z0(sp.limit(bra, k, 0) + 1) and z0(sp.limit(bra, k, sp.oo) - A / (1 - A)))

P("== TW1: Neon's non-variational M(Y) substitution ==")
# 1D test: E[phi] = (mu(phi') phi')' + M(phi'^2)^2 phi - 4piG rho ; Frechet derivative must be self-adjoint for an EL equation
X = sp.symbols("X"); phi = sp.Function("phi"); eta = sp.Function("eta"); r = sp.symbols("r")
Mf = sp.Function("Mf"); eps = sp.symbols("eps")
ph = phi(r) + eps * eta(r)
E_nv = sp.diff(ph, r) * 0 + Mf(sp.diff(ph, r)**2)**2 * ph                      # mass part only (the mu part is variational)
L_op = sp.diff(E_nv, eps).subs(eps, 0)
first_order_coeff = sp.simplify(sp.diff(L_op, sp.diff(eta(r), r)))
P(f"  linearised mass part: first-derivative coefficient {first_order_coeff}")
# self-adjoint form needs the first-derivative coefficient b to equal (coefficient of eta'')' ; mass part has no eta'' term
tw1_bites = not z0(first_order_coeff)
check("TW1 bites: non-variational operator has an odd first-derivative term with no eta'' partner (not self-adjoint)", tw1_bites)
P("  and its flux is J'(g) alone (no -(c^4/2) k' term): A_par = J'' >= 0 always, so it reports no convexity floor.")
RES["TW1_floor"] = "none (u1 -> 0)"

P("== TW2: flipped convexity sign ==")
# flipped: h(0) >= a0^2 Phi(u1) for every convex admissible H; counterexample k = 0 (H = J convex): 0 >= a0^2 Phi(u1) false
tw2 = float(Phi.subs(u, 1.0)) > 0
check("TW2 bites: k = 0 is convex and admissible but 0 >= a0^2 Phi(1) = %.4f a0^2 is false" % float(Phi.subs(u, 1.0)), tw2)

P("== S-curve barrier ==")
# max F on [0, g1] >= mean F = (H(g1) - H(0))/g1 = (J(g1) + h0)/g1 >= h0/g1 >= M^2 phi^2 / (2 g1)
P("  max_[0,g1] F >= (1/g1) int_0^g1 F = (H(g1) - H(0))/g1 = (J(g1) + h0)/g1 >= M_bg^2 phi^2/(2 g1) + J(g1)/g1.")
P("  Neon's barrier F(g_a) >= M_bg^2 phi^2/(2 g1) HOLDS (mean-value step), tighter by J(g1)/g1; free branch reached from the")
P("  captured branch only if g_N >= F_max, i.e. g_N g1 >= M_bg^2 phi^2/2 + J(g1).")
RES["Scurve"] = "derived: g_N g1 >= M^2 phi^2/2 + J(g1) (Neon's form without the J(g1) term holds as a weaker necessary condition)"

P("== Part B identity ==")
q, q3, Mb, Kp3 = sp.symbols("q q3 M_bg Kp3", positive=True)
Klow = Kp3 * (q - q3) + Mb**2 * (q - q3)**2
check("Part B: K(D) >= K'(q3)(D-q3) + M^2 (D-q3)^2 and with K'(q3) = 2 M^2 q3 this is M^2 (D^2 - q3^2)",
      z0(Klow.subs(Kp3, 2 * Mb**2 * q3) - Mb**2 * (q**2 - q3**2)))

RES["fail"] = FAIL
P(f"FAILED: {FAIL}" if FAIL else "ALL CHECKS PASS")
P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.")
import os
H = os.path.dirname(os.path.abspath(__file__))
json.dump(RES, open(os.path.join(H, "kyn1_sym.json"), "w"), indent=1, default=str)
open(os.path.join(H, "kyn1_sym.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(1 if FAIL else 0)

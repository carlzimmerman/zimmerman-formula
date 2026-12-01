#!/usr/bin/env python3
"""L3K1 Q1 (algebra) and Q6 (bare FRW linear limit), sympy. Criteria: CRITERIA.md (frozen, 934f0598a1).
Units c = 1; the overall c^4/(16 pi G) is dropped where it multiplies every term. Mostly-plus signature.
Static weak field: ds^2 = -(1 + 2 Phi) dt^2 + (1 - 2 Psi) dx^2, khronon phi = t + pi(x): to leading order u_i = d_i pi,
theta = lap(pi), a_i = d_i Phi (corrections O(d pi d d pi) are reported as a size estimate, C1 note).
  python3 -I -B l3k1_sym.py  -> l3k1_sym.json / .out (exit 0 iff every check passes; twins must bite)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."""
import os, sys, json, math
import sympy as sp
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
OUT, CHK = [], {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(name, ok, detail=""):
    CHK[name] = bool(ok); P(f"  [{'PASS' if ok else 'FAIL'}] {name}  {detail}")
RES = {}
beta, lam, th, A, thc, H, x, w, s = sp.symbols("beta lambda theta a theta_c H x w s", positive=True)
F = (th ** 3 + lam ** 3 * A ** 3) ** sp.Rational(2, 3)                 # |theta|, |a| > 0 branch
L_kh = 2 * A ** 2 - beta / 2 * F                                         # khronon part (per c^4/16 pi G)
L_EH_N = -2 * A ** 2                                                     # static Newtonian reduction of sqrt(-g) R at Psi = Phi (C8 derives it)

P("=" * 100); P("C8 first: the static weak-field reduction of sqrt(-g) R (needed for the Newtonian piece)"); P("=" * 100)
X, Y, Z, T, eps = sp.symbols("X Y Z T epsilon")
Ph = sp.Function("Phi")(X, Y, Z); Ps = sp.Function("Psi")(X, Y, Z)
crd = [T, X, Y, Z]
g = sp.diag(-(1 + 2 * eps * Ph), 1 - 2 * eps * Ps, 1 - 2 * eps * Ps, 1 - 2 * eps * Ps)
ginv = g.inv()
def series2(e): return sp.series(sp.expand(e), eps, 0, 3).removeO()
Gam = [[[series2(sum(ginv[a, d] * (sp.diff(g[d, b], crd[c]) + sp.diff(g[d, c], crd[b]) - sp.diff(g[b, c], crd[d])) for d in range(4)) / 2)
         for c in range(4)] for b in range(4)] for a in range(4)]
def Ric(b, c):
    e = 0
    for a in range(4):
        e += sp.diff(Gam[a][b][c], crd[a]) - sp.diff(Gam[a][b][a], crd[c])
        for d in range(4):
            e += Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a]
    return series2(e)
Rs = series2(sum(ginv[b, c] * Ric(b, c) for b in range(4) for c in range(4)))
sqg = series2(sp.sqrt(-g.det()).series(eps, 0, 3).removeO())
LR = series2(sqg * Rs)
grad = lambda f: [sp.diff(f, v) for v in (X, Y, Z)]
dot = lambda u, v: sum(a_ * b_ for a_, b_ in zip(u, v))
target = eps ** 2 * (2 * dot(grad(Ps), grad(Ps)) - 4 * dot(grad(Ph), grad(Ps)))
diff_ = sp.expand(LR - target)
# the difference must be a total derivative: its Euler-Lagrange derivatives in Phi and Psi vanish
from sympy.calculus.euler import euler_equations
elP = [sp.simplify(e.lhs) for e in euler_equations(diff_, [Ph, Ps], [X, Y, Z])]
check("C8a sqrt(-g) R = 2|grad Psi|^2 - 4 grad Phi.grad Psi + total derivative (O(eps^2))", all(e == 0 for e in elP), f"EL of the difference: {elP}")
# Psi equation with no Psi source from the khronon at linear order: -4 lap Psi + 4 lap Phi = 0 -> Psi = Phi; then L = -2 |grad Phi|^2
L_lin = 2 * dot(grad(Ps), grad(Ps)) - 4 * dot(grad(Ph), grad(Ps))
eqPsi = euler_equations(L_lin, [Ps], [X, Y, Z])[0].lhs
lap3 = lambda f: sp.diff(f, X, 2) + sp.diff(f, Y, 2) + sp.diff(f, Z, 2)
lapPs, lapPh = lap3(Ps), lap3(Ph)
check("C8b Psi equation from EH alone: lap(Psi - Phi) = 0 -> Psi = Phi at linear order",
      sp.simplify(eqPsi - (4 * lapPh - 4 * lapPs)) == 0 or sp.simplify(eqPsi + (4 * lapPh - 4 * lapPs)) == 0, f"EL_Psi = {sp.simplify(eqPsi)}")
red = sp.simplify(L_lin.subs(Ps, Ph).doit())
check("C8c at Psi = Phi the EH static Lagrangian is -2 |grad Phi|^2 (the Newtonian piece)", sp.simplify(red + 2 * dot(grad(Ph), grad(Ph))) == 0, f"{red}")
# size of the khronon's own Psi source: sqrt(-g) multiplies -(beta/2) F by (1 + Phi - 3 Psi); a^2 = (1 + 2 Psi) |grad Phi|^2:
# both are O(F) or O(F Phi): second order. Estimate the potential they induce relative to Phi at r_M (deep regime F ~ theta_c^2):
#   delta(Psi - Phi) ~ beta F r_M^2 ~ beta theta_c^2 r_M^2 = 4 (a0/c^2)^2 r_M^2 / 1 ; Phi ~ a0 r_M / c^2  -> ratio ~ 4 a0 r_M / c^2.
G_SI, C_SI, MSUN = 6.674e-11, 2.99792458e8, 1.98892e30
RES["C8_ratio_estimate"] = {}
for foot, a0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
    rM = math.sqrt(G_SI * 1e11 * MSUN / a0); RES["C8_ratio_estimate"][foot] = 4 * a0 * rM / C_SI ** 2
P(f"  C8 size estimate (Psi - Phi)/Phi at r_M of a 1e11 Msun galaxy, from the khronon's second-order source: "
  + ", ".join(f"{k} {v:.1e}" for k, v in RES["C8_ratio_estimate"].items()) + "  (reported; 'Psi = Phi at linear order')")
P("  C1 note: the a_i correction from u.grad u_i is O(d pi d d pi) ~ theta^2 r, relative to a ~ theta_c r / few: ~1e-6 at galaxy radii (reported)")

P("=" * 100); P("C1-C7, C9, C10"); P("=" * 100)
# C1: pi equation. L(pi, Phi) = -(beta/2) F(theta = lap pi, a = |grad Phi|); EL in pi = lap( dL/dtheta ).
pi_ = sp.Function("pi")(X, Y, Z)
lap = lambda f: sp.diff(f, X, 2) + sp.diff(f, Y, 2) + sp.diff(f, Z, 2)
Ffun = sp.Function("F")
L1 = Ffun(lap(pi_), sp.sqrt(dot(grad(Ph), grad(Ph))))
el = euler_equations(L1, [pi_], [X, Y, Z])[0].lhs
Pi_expr = sp.Subs(sp.Derivative(Ffun(th, A), th), (th, A), (lap(pi_), sp.sqrt(dot(grad(Ph), grad(Ph)))))
c1 = sp.simplify(el.doit() - lap(Pi_expr.doit()).doit())
check("C1 Euler-Lagrange in pi of F(lap pi, |grad Phi|) equals lap(dF/dtheta): nabla^2 Pi_theta = 0", c1 == 0, f"residual {c1}")
# C2
Pi = sp.diff(L_kh, th)
c2 = sp.simplify(Pi - (-beta * th ** 2 * (th ** 3 + lam ** 3 * A ** 3) ** sp.Rational(-1, 3)))
check("C2 Pi_theta = -beta theta^2 (theta^3 + lambda^3 a^3)^(-1/3)", c2 == 0, f"residual {c2}")
# C3
c3 = sp.simplify(Pi.subs(A, 0).subs(th, 3 * H) - (-3 * beta * H))
check("C3 cosmic value (a = 0, theta = 3H/c): Pi_theta = -3 beta H/c", c3 == 0, f"residual {c3}")
# C4: Pi = -beta theta_c  <=>  theta^6 = theta_c^3 (theta^3 + lambda^3 a^3); with theta = theta_c w^(1/3), lambda a = theta_c x
cons = sp.expand(th ** 6 - thc ** 3 * (th ** 3 + lam ** 3 * A ** 3))
c4 = sp.simplify(cons.subs({th: thc * w ** sp.Rational(1, 3), A: thc * x / lam}) / thc ** 6 - (w ** 2 - w - x ** 3))
check("C4 the constraint is w^2 - w - x^3 = 0 (w = (theta/theta_c)^3, x = lambda a/theta_c)", c4 == 0, f"residual {c4}")
wsol = (1 + sp.sqrt(1 + 4 * x ** 3)) / 2
check("C4b w = (1 + sqrt(1 + 4x^3))/2 solves it", sp.simplify(wsol ** 2 - wsol - x ** 3) == 0)
# C10 / units: x = lambda a / theta_c = g / a0 with a0 = c^2 theta_c / lambda = (3 sqrt(beta)/2) c H
a0_sym = thc / lam
check("C10a a0 = theta_c/lambda = (3 sqrt(beta)/2) H at theta_c = 3H, lambda = 2/sqrt(beta)", sp.simplify(a0_sym.subs({thc: 3 * H, lam: 2 / sp.sqrt(beta)}) - 3 * sp.sqrt(beta) / 2 * H) == 0)
# C5: Euler-Lagrange flux at fixed theta (fixed pi), with the EH Newtonian piece; Newton's flux is d(-2a^2)/da = -4a
Ltot = L_EH_N + L_kh
flux_EL = sp.diff(Ltot, A)
mu_EL = sp.simplify(flux_EL / (-4 * A))
lam_v = 2 / sp.sqrt(beta)
mu_EL_x = sp.simplify(mu_EL.subs(lam, lam_v).subs({th: thc * w ** sp.Rational(1, 3)}).subs(A, thc * x / lam_v))
c5 = sp.simplify((mu_EL_x ** 3 - x ** 3 / w ** 2).subs(x ** 3, w ** 2 - w))   # on the constraint w^2 = w + x^3 (C4)
check("C5 Euler-Lagrange (vary Phi at fixed pi, then impose Pi_theta = const): mu = x / w^(2/3) on the constraint (mu^3 residual)", c5 == 0, f"mu_EL = {mu_EL_x}")
# Routhian: R = L - Pi theta at fixed Pi; dR/da = dL/da + (dL/dtheta - Pi) dtheta/da = dL/da on shell
Pc = sp.Symbol("Pi_c"); thf = sp.Function("thf")(A)
Rr = Ltot.subs(th, thf) - Pc * thf
dR = sp.diff(Rr, A)
dR_on = sp.simplify(dR.subs(sp.Derivative(thf, A), sp.Symbol("tp")).subs(thf, th) - flux_EL - (Pi - Pc) * sp.Symbol("tp"))
check("C5b Routhian flux at fixed Pi_theta equals the Euler-Lagrange flux on shell (dL/dtheta = Pi)", dR_on == 0, f"residual {dR_on}")
# naive envelope: substitute theta(a) into L and differentiate in a (WRONG elimination); report how it differs
wfun = lambda xx: (1 + sp.sqrt(1 + 4 * xx ** 3)) / 2
bnum = sp.Rational(1, 100)
def naive_mu(xv):
    a_ = sp.Symbol("a_"); lv = 2 / sp.sqrt(bnum)
    thx = (wfun(lv * a_)) ** sp.Rational(1, 3)                         # theta_c = 1
    Lx = (L_EH_N + L_kh).subs({beta: bnum, lam: lv}).subs(A, a_).subs(th, thx)
    return float((sp.diff(Lx, a_) / (-4 * a_)).subs(a_, xv / lv))
def el_mu(xv): return float(xv / wfun(sp.Float(xv)) ** sp.Rational(2, 3))
nv = {xv: (naive_mu(xv), el_mu(xv)) for xv in (0.1, 1.0, 10.0)}
RES["naive_envelope_mu"] = {str(k): v for k, v in nv.items()}
P("  envelope comparison (reported): naive d/da L(theta(a), a) / (-4a) vs Euler-Lagrange mu at x = 0.1, 1, 10: "
  + "; ".join(f"{k}: {v[0]:.5f} vs {v[1]:.5f}" for k, v in nv.items()))
diff_naive = any(abs(v[0] - v[1]) > 1e-6 for v in nv.values())
P(f"  -> the naive envelope {'DIFFERS' if diff_naive else 'agrees'}; the Routhian (C5b) is the correct elimination since Pi_theta = -beta theta_c != 0")
RES["naive_differs"] = diff_naive
# C6 limits
mux = x / wsol ** sp.Rational(2, 3)
phi = (1 + sp.sqrt(5)) / 2
c6a = sp.nsimplify(sp.simplify(mux.subs(x, 1) - phi ** sp.Rational(-2, 3)))
check("C6a mu(1) = phi^(-2/3)", sp.simplify(mux.subs(x, 1) - phi ** sp.Rational(-2, 3)) == 0 or abs(float(mux.subs(x, 1) - phi ** sp.Rational(-2, 3))) < 1e-14,
      f"mu(1) = {float(mux.subs(x, 1)):.6f}")
RES["mu1"] = float(mux.subs(x, 1))
t = sp.Symbol("t", positive=True)                                       # x = 1/t^2, t -> 0 (high x)
ser_hi = sp.series(mux.subs(x, 1 / t ** 2), t, 0, 5).removeO()
check("C6b high x: mu = 1 - 1/(3 x^(3/2)) + O(x^-3)", sp.simplify(ser_hi - (1 - t ** 3 / 3)) == 0, f"series {sp.simplify(ser_hi)}")
ser_lo = sp.series(mux, x, 0, 5).removeO()
check("C6c deep x: mu = x + O(x^4)  ->  g = sqrt(a0 g_N)", sp.simplify(ser_lo - x) == 0 or sp.simplify(ser_lo - (x - sp.Rational(2, 3) * x ** 4)) == 0, f"series {ser_lo}")
# delta g at high x: g/g_N - 1 = 1/mu - 1 ~ 1/(3 x^(3/2)) -> delta g = a0 x /(3 x^(3/2)) = a0/(3 sqrt x)
ser_nu = sp.series((1 / mux).subs(x, 1 / t ** 2) - 1, t, 0, 5).removeO()
check("C6d delta g / g_N = 1/(3 x^(3/2)) + ... so delta g -> a0 / (3 sqrt x)", sp.simplify(sp.expand(ser_nu) - t ** 3 / 3) == 0, f"{sp.simplify(ser_nu)}")
# C7 cancellation and twin T3
c7 = sp.simplify(2 - beta / 2 * lam_v ** 2)
check("C7 beta lambda^2 = 4: 2 a^2 - (beta/2) lambda^2 a^2 = 0", c7 == 0, f"residual {c7}")
lam_T3 = sp.Rational(11, 10) * 2 / sp.sqrt(beta)
c7T3 = sp.simplify(2 - beta / 2 * lam_T3 ** 2)
muT3_hi = sp.limit(sp.simplify(flux_EL.subs(lam, lam_T3) / (-4 * A)).subs(th, sp.Integer(1)), A, sp.oo)
check("T3 twin bites: lambda = 1.1 x 2/sqrt(beta) leaves a^2 residual != 0 and high-x mu -> constant != 1 (delta g/g_N -> nonzero)",
      c7T3 != 0 and sp.simplify(muT3_hi - 1) != 0, f"residual {c7T3}; mu(high x) -> {muT3_hi}; delta g/g_N -> {sp.nsimplify(1 / muT3_hi - 1)}")
RES["T3"] = dict(residual=str(c7T3), mu_high=str(muT3_hi), dg_over_gN_high=float(1 / muT3_hi - 1))
# C9 FRW: sqrt(-g) R for diag(-N^2, a^2, a^2, a^2) and theta = 3 adot/(a N); G_cosmo = G/(1 + 3 beta/4)
tt = sp.Symbol("t"); af = sp.Function("af")(tt); Nf = sp.Function("Nf")(tt)
crd4 = [tt, X, Y, Z]; g4 = sp.diag(-Nf ** 2, af ** 2, af ** 2, af ** 2); gi4 = g4.inv()
Gm = [[[sp.simplify(sum(gi4[a_, d] * (sp.diff(g4[d, b], crd4[c]) + sp.diff(g4[d, c], crd4[b]) - sp.diff(g4[b, c], crd4[d])) for d in range(4)) / 2)
        for c in range(4)] for b in range(4)] for a_ in range(4)]
def Ric4(b, c):
    e = 0
    for a_ in range(4):
        e += sp.diff(Gm[a_][b][c], crd4[a_]) - sp.diff(Gm[a_][b][a_], crd4[c])
        for d in range(4): e += Gm[a_][a_][d] * Gm[d][b][c] - Gm[a_][c][d] * Gm[d][b][a_]
    return e
R4 = sp.simplify(sum(gi4[b, c] * Ric4(b, c) for b in range(4) for c in range(4)))
LR4 = sp.simplify(Nf * af ** 3 * R4)
theta_frw = 3 * sp.diff(af, tt) / (af * Nf)
Lfrw = LR4 - beta / 2 * Nf * af ** 3 * theta_frw ** 2                    # F = theta^2 at a = 0
target = -6 * (1 + 3 * beta / 4) * af * sp.diff(af, tt) ** 2 / Nf
el_frw = [sp.simplify(e.lhs) for e in euler_equations(sp.expand(Lfrw - target), [af, Nf], [tt])]
check("C9 FRW: sqrt(-g)[R - (beta/2) theta^2] = -6 (1 + 3beta/4) a adot^2 / N + total derivative -> G_cosmo = G/(1 + 3 beta/4)", all(e == 0 for e in el_frw), f"EL of difference {el_frw}")
# C10 beta per footing
H0 = 67.4e3 / 3.0857e22
RES["beta"] = {}
for foot, a0, ref in (("canonical", 9.3603e-11, 9.08e-3), ("alt", 1.1312e-10, 1.326e-2)):
    b = (2 * a0 / (3 * C_SI * H0)) ** 2; RES["beta"][foot] = b
    check(f"C10b / KA6 beta ({foot}) = (2 a0/(3 c H0))^2 equals Neon's {ref} to 3 s.f.", float(f"{b:.3g}") == float(f"{ref:.3g}") or abs(b / ref - 1) < 5e-3, f"{b:.5e}")
# T1 monomial: L = -2a^2 + 2a^2 - (beta/2) theta^2 - lw a^3/theta
lw, kap = sp.symbols("lambda_w kappa", positive=True)
LT1 = L_EH_N + 2 * A ** 2 - beta / 2 * th ** 2 - lw * A ** 3 / th
PiT1 = sp.diff(LT1, th); muT1 = sp.simplify(sp.diff(LT1, A) / (-4 * A))
# normalise: a = theta_c kappa x, theta = theta_c s, with lw kappa^3 = beta theta_c^... (theta_c = 1): constraint Pi = -beta
consT1 = sp.simplify((PiT1 + beta).subs({th: s, A: kap * x}))
norm = {lw: sp.Rational(4, 3) / kap}                                     # (3 lw/4) kappa = 1 -> mu -> x/s scale
kap_v = sp.solve(sp.Eq(sp.Rational(4, 3) / kap * kap ** 3, beta), kap)[0] # lw kappa^3 = beta
consT1n = sp.simplify((consT1.subs(norm).subs(kap, kap_v)) * s ** 2 / beta)
muT1n = sp.simplify(muT1.subs({th: s, A: kap * x}).subs(norm).subs(kap, kap_v))
check("T1 monomial algebra: constraint s^3 - s^2 - x^3 = 0 and mu = x/s (normalised so mu -> 1)",
      sp.simplify(sp.expand(consT1n) - (-(s ** 3 - s ** 2 - x ** 3))) == 0 or sp.simplify(sp.expand(consT1n) - (s ** 3 - s ** 2 - x ** 3)) == 0,
      f"constraint x s^2/beta: {sp.expand(consT1n)}; mu = {muT1n}")
check("T1 monomial mu = x/s", sp.simplify(muT1n - x / s) == 0, f"{muT1n}")
P("=" * 100); P("Q6 bare FRW linear limit"); P("=" * 100)
ser_a = sp.series(F.subs(th, thc), A, 0, 4).removeO()
coef2 = sp.simplify(ser_a.coeff(A, 2)); coef3 = sp.simplify(ser_a.coeff(A, 3))
alphaB_lin = sp.simplify(2 - beta / 2 * coef2)
P(f"  F about a = 0 on FRW (theta = theta_c): {sp.simplify(ser_a)}; |a|^2 coefficient {coef2}; |a|^3 coefficient {coef3}")
P(f"  alpha_B at linear order = {alphaB_lin}; G_N = G/(1 - alpha_B/2) -> {'infinite' if alphaB_lin == 2 else alphaB_lin}; "
  f"linear static Phi kinetic coefficient -2 + 2 - (beta/2) * {coef2} = {sp.simplify(-2 + 2 - beta / 2 * coef2)}")
strong = (coef2 == 0)
check("Q6 the |a|^2 coefficient of F about a = 0 vanishes: the linear Phi kinetic term on FRW is zero (strong coupling)", strong)
RES["Q6"] = dict(a2_coefficient=str(coef2), alpha_B_linear=str(alphaB_lin), word="BARE TERM FAILS COSMOLOGY" if strong else "PASSES")
P(f"  Q6 word: {RES['Q6']['word']}; a K(Q) sector would fall under KR1's GC-T (stated, not re-run)")
# words
claims_ok = all(CHK[k] for k in CHK if k.startswith("C"))
RES["Q1_word"] = "ALGEBRA HOLDS" if claims_ok else "ALGEBRA FAILS (see checks)"
RES["checks"] = CHK
P(f"\nQ1 word: {RES['Q1_word']} (the elimination is the Routhian / Euler-Lagrange one; the naive envelope {'differs' if diff_naive else 'agrees'})")
twins_ok = CHK.get("T3 twin bites: lambda = 1.1 x 2/sqrt(beta) leaves a^2 residual != 0 and high-x mu -> constant != 1 (delta g/g_N -> nonzero)", False)
json.dump(RES, open(os.path.join(HERE, "l3k1_sym.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, "l3k1_sym.out"), "w").write("\n".join(OUT) + "\nkappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.\n")
sys.exit(0 if all(CHK.values()) else 1)

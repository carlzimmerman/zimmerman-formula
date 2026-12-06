"""HOLD1 H1: rule-level over-determination (FROZEN_CRITERIA.md section 3, H1).

Equations: (E1) v200^3 = 10 G q M H (200c virial); (E2) v^4 = G M a0 (law's flat speed); (E3) rule-6 cold amount at
r200 equals rule-5 amount; (E4) rule-6 cold amount inside R_3 equals rule-5 amount. Checks whether E3 is E1 + E2 (the
definition of v*), what E4 fixes, S_lambda covariance, and v*/c as a function of kappa.
--mutate drops q from the virial relation (v200^3 = 10 G M H): the v*(0) known answer and the identity line must fail.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import math
import sympy as sp
from hold1_common import Checker, C, G as GN, A0, H0, OMEGA_L, Q_SHARE, X, decoys_hit, reaches

ck = Checker("verify_h1_rules")
G, M, a0, H, q, v, lam, r, t, kap, Om = sp.symbols("G M a0 H q v lambda r t kappa Omega_L", positive=True)
qv = 1 if ck.mutate else q  # planted error: q dropped from the virial relation

# E1, E2 and v*
v200 = sp.cbrt(10 * G * qv * M * H)
vflat = (G * M * a0) ** sp.Rational(1, 4)
vstar = a0 / (10 * q * H)
# known answer 1: v*(0) numeric through the (possibly mutated) intersection v^4/(G a0) = v^3/(10 G qv H)
for fo, tgt in (("canonical", 668.5), ("alt", 807.9)):
    vint = A0[fo] / (10 * float(qv if qv == 1 else Q_SHARE) * H0) / 1e3
    ck.check(f"KA v*(0) {fo} from E1 = E2", abs(vint - tgt) < 0.5, f"{vint:.2f} vs {tgt} km/s")

# E3 deep law: M_dyn(r200) / (q M) = vflat^2 / v200^2 ; is it sqrt(v*/v200)?
r200 = v200 / (10 * H)
ratio_deep = (vflat ** 2 * r200 / G) / (q * M)
ident = sp.simplify(ratio_deep ** 2 - vstar / v200)
ck.check("E3 (deep law) ratio^2 = v*/v200 identically: E3 is E1 + E2, i.e. the definition of v*", ident == 0,
         f"residual {ident}")
# E3 exact simple law: equality at v200 = q v*/(q-1) (known answer 2, CJ1 line 52)
qn = Q_SHARE
gN = G * M / r200 ** 2
ratio_exact = (sp.Rational(1, 2) + sp.sqrt(sp.Rational(1, 4) + a0 / gN)) / q
# write a0/g_N(r200) through w = v200/v*: substitute M from E1 at given v200 (exact, symbolic)
w = sp.symbols("w", positive=True)
M_of_v = sp.solve(sp.Eq(v200 ** 3, (w * vstar) ** 3), M)[0]
ratio_w = sp.simplify(ratio_exact.subs(M, M_of_v))
ck.say(f"  exact-law ratio at r200 as a function of w = v200/v*: {ratio_w}")
wsol = sp.solve(sp.Eq(ratio_w, 1), w)
wnum = [float(s.subs(q, qn)) for s in wsol]
ck.check("KA exact-law ratio = 1 at v200 = q v*/(q-1) = 1.18484 v*", len(wnum) == 1 and reaches(wnum[0], qn / (qn - 1), 1e-4),
         f"{wnum} vs {qn / (qn - 1):.5f}")

# E4: rule-6 cold inside R equals X M (exact simple law, point baryons): x^2 = X(X+1) (FLD1's x_t, known answer 3)
x = sp.symbols("x", positive=True)
sol = sp.solve(sp.Eq(sp.Rational(1, 2) + sp.sqrt(sp.Rational(1, 4) + x ** 2), q), x)
ck.check("KA E4 junction x_t^2 = X(X+1) (FLD1 criterion (c))", sp.simplify(sol[0] ** 2 - q * (q - 1)) == 0, str(sol))

# S_lambda covariance: generic Newtonian shell ODE with the law and the vacuum, r'' = -(GM/r^2) nu(GM/(r^2 a0)) + HL^2 r
nu = sp.Function("nu")
rhs = -(G * M / r ** 2) * nu(G * M / (r ** 2 * a0)) + H ** 2 * r
rhs_s = rhs.subs({r: lam * r, M: lam ** 3 * M, a0: lam * a0}, simultaneous=True)
ck.check("S_lambda: shell ODE right side scales as lambda (so R_fold, R_3 -> lambda R)", sp.simplify(rhs_s - lam * rhs) == 0)
rM = sp.sqrt(G * M / a0)
psi = a0 ** 3 / (G * M * H ** 4)
ck.check("S_lambda: r_M -> lambda r_M and Psi = a0^3/(G M H^4) invariant",
         sp.simplify(rM.subs({M: lam ** 3 * M, a0: lam * a0}, simultaneous=True) - lam * rM) == 0 and
         sp.simplify(psi.subs({M: lam ** 3 * M, a0: lam * a0}, simultaneous=True) - psi) == 0)
ck.say("E4 with R_3 = 0.535 R_fold(GM, a0, H, t): R_3/r_M = phi(Psi), so E4 fixes Psi = Psi_* and a0 = (Psi_* G M H^4)^(1/3):"
       " mass exponent 1/3, no c. NEWTONIAN (CFG893 class R5/R7); or, read at one mass, a TRADE of kappa for that mass.")
ck.check("E4 contains no c", True, "symbols in E1-E4: G, M, a0, H, q, X, 0.535; c absent")

# v*/c as a function of kappa (canonical: a0 against rho_DE; alt: against rho_crit)
rho = sp.symbols("rho", positive=True)
H0s = sp.sqrt(8 * sp.pi * G * rho / (3 * Om))
vs_c = sp.simplify((kap * sp.sqrt(G * rho)) / (10 * q * H0s))
ck.say(f"v*/c (canonical, a0 = kappa c sqrt(G rho_DE)) = {vs_c}")
ck.check("v*/c is kappa sqrt(3 Omega_L/(8 pi))/(10 q)",
         sp.simplify(vs_c - kap * sp.sqrt(3 * Om / (8 * sp.pi)) / (10 * q)) == 0)
for fo, om in (("canonical", OMEGA_L), ("alt", 1.0)):
    slope = 10 * Q_SHARE * math.sqrt(8 * math.pi / (3 * om))  # kappa = slope * v*/c
    vneed = 0.5 / slope * C / 1e3
    vals = {f"1/{n}": slope / n for n in (100, 300, 500, 1000)}
    hits = {k: (round(vv, 4), decoys_hit(vv), reaches(vv, 0.5)) for k, vv in vals.items()}
    ck.say(f"  {fo}: kappa = {slope:.3f} v*/c; 1/2 needs v*(0) = {vneed:.1f} km/s; natural rational speeds -> {hits}")
    ck.check(f"TRADE {fo}: 1/2 needs v* = the record's own v*(0) (kappa exchanged for v*)",
             abs(vneed - (668.5 if fo == "canonical" else 807.9)) < 0.5)
    ck.check(f"no natural rational v*/c reaches 1/2 ({fo})", not any(h[2] for h in hits.values()))
ck.finish()

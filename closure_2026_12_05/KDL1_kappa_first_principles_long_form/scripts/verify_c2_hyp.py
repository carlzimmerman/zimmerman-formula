#!/usr/bin/env python3
"""KDL1 C2 HYP: do hyperbolicity, ghost-freedom, sound-speed, convexity or clock-inertia conditions of form B's action
bound any dimensionless combination containing a0 (hence kappa)?

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
Units c = 1, K = 4 pi G. Usage: python3 verify_c2_hyp.py [--mutate]
--mutate plants a clock inertia chi - eps (a0^2/Lambda) mu_K^2/K, a condition that mixes scales: the scale test must FAIL.
"""
import sys
import sympy as sp

MUT = "--mutate" in sys.argv
fails = []


def check(name, ok, detail=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f": {detail}" if detail else ""))
    if not ok:
        fails.append(name)


K, Lam, a0, b, muK, Ls, Ac, s = sp.symbols("K Lambda a0 b mu_K Lstar A_c s", positive=True)
p, A, Pi, Qb, k = sp.symbols("p A Pi Qbar k", positive=True)
xv, uv, qv = sp.symbols("x u q", positive=True)
gam = K * Ls**2 / 2

conds = {}   # name -> (expression in the action's constants and fields, substitution to dimensionless args)

# 1. convexity of W on its domain p < a0
W = (a0**2 / K) * (-p / a0 - sp.log(1 - p / a0))
Wpp = sp.simplify(sp.diff(W, p, 2))
check("1 W'' = 1/(K (1 - p/a0)^2) > 0 on p < a0", sp.simplify(Wpp - 1 / (K * (1 - p / a0) ** 2)) == 0)
conds["K W''"] = (K * Wpp, {p: xv * a0})

# 2. the law's static operator (Legendre dual J): J'/A and J'' (both > 0); the effective operator div(mu grad Phi)
u = A / a0
J = (a0**2 / K) * (u - sp.log(1 + u))
Jp = sp.simplify(sp.diff(J, A))
Jpp = sp.simplify(sp.diff(J, A, 2))
check("2 J'/A = 1/(K (1+u)) > 0", sp.simplify(Jp / A - 1 / (K * (1 + u))) == 0)
check("2 J'' = 1/(K (1+u)^2) > 0", sp.simplify(Jpp - 1 / (K * (1 + u) ** 2)) == 0)
mu = uv / (1 + uv)
lam_t = mu
lam_l = sp.simplify(sp.diff(uv * mu, uv))
check("2 static operator eigenvalues mu(u) = u/(1+u) and d(u mu)/du = (u^2+2u)/(1+u)^2, both > 0 for u > 0",
      sp.simplify(lam_l - (uv**2 + 2 * uv) / (1 + uv) ** 2) == 0)
check("2 both vanish only at u = 0 (degenerate ellipticity at A = 0), for every a0",
      lam_t.subs(uv, 0) == 0 and lam_l.subs(uv, 0) == 0)
conds["K J''"] = (K * Jpp, {A: uv * a0})
conds["K J'/A"] = (K * Jp / A, {A: uv * a0})

# 3. convexity of F on the blend's pure pieces (the C^4 layer is convex on the record: RMF1, AC21)
f_low = Ac / 30 * qv**6
f_high = qv**2 / 2
check("3 f'' = A_c q^4 >= 0 for q <= 1/2", sp.simplify(sp.diff(f_low, qv, 2) - Ac * qv**4) == 0)
check("3 f'' = 1 for q >= 1", sp.diff(f_high, qv, 2) == 1)
Fpp_low = sp.diff(b**2 * f_low.subs(qv, Pi / b), Pi, 2)
conds["b^2 F''_low / b^2"] = (Fpp_low, {Pi: qv * b})

# 4. the screen's coefficient 1 + gamma_L F'(Pi) > 0 (F' >= 0 for Pi >= 0, F = 0 for Pi <= 0)
Fp_high = sp.diff(b**2 * f_high.subs(qv, Pi / b), Pi)
coef = 1 + gam * Fp_high
check("4 1 + gamma_L F'(Pi) = 1 + K L*^2 Pi/2 on the quadratic branch: positive, contains no a0",
      sp.simplify(coef - (1 + K * Ls**2 * Pi / 2)) == 0 and a0 not in coef.free_symbols)
conds["1 + gamma F'"] = (coef, {Pi: qv * b})

# 5. dust branch: speed and inertia (DOF1 section 4)
cs2 = (Qb - 1) / Qb
chi = (Qb**2 * muK**2 + k**2) / (K * Qb)
if MUT:
    chi = chi - sp.Rational(1, 9) * (a0**2 / Lam) * muK**2 / K
check("5 dust c_s^2 = (Qbar-1)/Qbar lies in [0, 1) for Qbar >= 1 (real, subluminal)",
      sp.simplify(1 - cs2 - 1 / Qb) == 0)
check("5 clock inertia chi > 0 for every k (positive kinetic term)",
      sp.simplify(chi - (Qb**2 * muK**2 + k**2) / (K * Qb)) == 0)
conds["c_s^2"] = (cs2, {})
conds["K chi / mu_K^2"] = (K * chi / muK**2, {k: sp.Symbol("kk", positive=True) * muK})

# 6. Schwarzschild-de Sitter static clock: the degeneracy locus A = 0 sits at the turnaround r_t = (3GM/Lambda)^(1/3)
GM, r = sp.symbols("GM r", positive=True)
Ast = GM / r**2 - Lam * r / 3
rt = sp.solve(sp.Eq(Ast, 0), r)
check("6 the static clock's degenerate surface (u = 0) is the turnaround r_t = (3 GM/Lambda)^(1/3), free of a0",
      len(rt) == 1 and a0 not in rt[0].free_symbols, str(rt))

# 7. scale test: every condition, written in its dimensionless arguments, is unchanged under a0 -> s a0
for name, (expr, sub) in conds.items():
    e = sp.simplify(expr.subs(sub))
    e_s = sp.simplify(expr.subs(a0, s * a0).subs({kk: vv.subs(a0, s * a0) for kk, vv in sub.items()}))
    same = sp.simplify(e - e_s) == 0
    free = a0 not in e.free_symbols
    check(f"7 scale test [{name}]: depends on a0 only through its dimensionless argument", same and free, str(e))

# 8. which constants each condition can bound (the dimensionless combination it reads)
print("INFO the combinations the health conditions read:")
print("  W, J, operator: u = |A|/a0 or x = K|P|/a0 only (a0 is the unit of its own argument)")
print("  F: q = Pi/b only;  screen: K L*^2 Pi = (Lambda L*^2)(2 K b/Lambda)(Pi/b) -> I3 x I2 x q, no a0")
print("  dust: Qbar and k/mu_K only;  de Sitter quadratic order: blind to a0 and b (C1 line e)")
print("  The domains realised by solutions (u in [0, inf) by C1's bijection, q >= 0, Qbar >= 1) do not depend on I1.")

print()
if fails:
    print(f"C2 HYP: {len(fails)} FAIL line(s): {fails}")
    sys.exit(1)
print("C2 HYP: all lines PASS. Every health condition is homogeneous in a0: kappa drops out; no bound on I1.")
print("WORD: KILLED (kappa drops out).")

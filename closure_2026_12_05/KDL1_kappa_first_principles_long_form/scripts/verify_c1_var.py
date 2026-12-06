#!/usr/bin/env python3
"""KDL1 C1 VAR: does any equation, constraint or identity of form B's action link a0 to Lambda (or to b)?

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
Units c = 1, K = 4 pi G. Usage: python3 verify_c1_var.py [--mutate]
--mutate plants a term (Lambda/a0^2) p^2/(2K) in W that links the constants; at least one line must FAIL (exit 1).
"""
import sys
import sympy as sp

MUT = "--mutate" in sys.argv
fails = []


def check(name, ok, detail=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f": {detail}" if detail else ""))
    if not ok:
        fails.append(name)


K, Lam, a0, b, muK, gam, Ac = sp.symbols("K Lambda a0 b mu_K gamma_L A_c", positive=True)
R, Q, PA, p, Pi, lam_nP = sp.symbols("R Q PA p Pi lam_nP", real=True)
eps = sp.Rational(1, 7)

# ---- the Lagrangian density at fixed fields (scalar slots) ----
x = p / a0
W = (a0**2 / K) * (-x - sp.log(1 - x))
if MUT:
    W = W + eps * (Lam / a0**2) * p**2 / (2 * K)
Fsmall = b**2 * (Ac / 30) * (Pi / b) ** 6          # the blend's piece for Pi/b <= 1/2
L = (R - 2 * Lam + 2 * muK**2 * (Q - 1) ** 2) / (4 * K) + PA - W - gam * Fsmall + lam_nP

# (a) additive separability in the constants
pairs = [(a0, Lam), (a0, b), (Lam, b), (a0, muK), (Lam, muK), (b, muK)]
for c1, c2 in pairs:
    mixed = sp.simplify(sp.diff(L, c1, c2))
    check(f"a separability d2L/d{c1}d{c2} = 0", mixed == 0, str(mixed))

# (c) Taylor coefficients of W, its Legendre dual J, and F (known answers: KAV1 R3)
Wser = sp.series(W, p, 0, 5).removeO()
check("c W quadratic coefficient is 1/(2K), a0-free and Lambda-free",
      sp.simplify(Wser.coeff(p, 2) - 1 / (2 * K)) == 0, str(sp.simplify(Wser.coeff(p, 2))))
check("c W cubic coefficient is 1/(3 K a0)", sp.simplify(Wser.coeff(p, 3) - 1 / (3 * K * a0)) == 0)
A = sp.symbols("A", positive=True)
# Legendre: maximise p A / K - W(p) over p (P.A with K|P| = p)
Wtrue = (a0**2 / K) * (-x - sp.log(1 - x))
pstar = sp.solve(sp.diff(p * A / K - Wtrue, p), p)
pstar = [s for s in pstar if sp.simplify(s - a0 * A / (a0 + A)) == 0]
check("c Legendre maximiser K|P| = a0 u/(1+u)", len(pstar) == 1)
u = A / a0
J = sp.simplify((p * A / K - Wtrue).subs(p, a0 * A / (a0 + A)))
check("c J(A) = (a0^2/K)[u - ln(1+u)] (QX17 K0 / RTS1 R04)",
      sp.simplify(sp.expand_log(J - (a0**2 / K) * (u - sp.log(1 + u)), force=True)) == 0)
Jser = sp.series((a0**2 / K) * (u - sp.log(1 + u)), A, 0, 5).removeO()
check("c KNOWN ANSWER KAV1 R3: J = A^2/(2K) - A^3/(3 K a0) + ...",
      sp.simplify(Jser.coeff(A, 2) - 1 / (2 * K)) == 0 and sp.simplify(Jser.coeff(A, 3) + 1 / (3 * K * a0)) == 0)
check("c KNOWN ANSWER KAV1 R3: F = A_c Pi^6 / (30 b^4) near 0, first b-dependence at sixth order",
      sp.simplify(Fsmall - Ac * Pi**6 / (30 * b**4)) == 0 and all(sp.diff(Fsmall, Pi, k).subs(Pi, 0) == 0 for k in range(6)))
check("c the blend coefficient A_c/30 = 122363904/44610575",
      sp.Rational(734183424, 8922115) / 30 == sp.Rational(122363904, 44610575))

# (b) de Sitter background in E1-E5: FRW with N = 1, a = exp(H t), P = 0, Q = 1
t, xx, yy, zz, H = sp.symbols("t x y z H", positive=True)
coords = [t, xx, yy, zz]
aa = sp.exp(H * t)
g = sp.diag(-1, aa**2, aa**2, aa**2)
ginv = g.inv()
n = 4
Gam = [[[sum(ginv[i, l] * (sp.diff(g[l, j], coords[k]) + sp.diff(g[l, k], coords[j]) - sp.diff(g[j, k], coords[l]))
             for l in range(n)) / 2 for k in range(n)] for j in range(n)] for i in range(n)]


def ricci(j, k):
    return sp.simplify(sum(sp.diff(Gam[i][j][k], coords[i]) - sp.diff(Gam[i][j][i], coords[k])
                           + sum(Gam[i][i][l] * Gam[l][j][k] - Gam[i][k][l] * Gam[l][j][i] for l in range(n))
                           for i in range(n)))


Ric = sp.Matrix(n, n, lambda j, k: ricci(j, k))
Rs = sp.simplify(sum(ginv[i, j] * Ric[i, j] for i in range(n) for j in range(n)))
Gmn = sp.simplify(Ric - Rs * g / 2)
# Clock-sector stresses at P = 0, A = 0, Pi = 0, Q = 1: W(0) = 0, F(0) = F'(0) = 0, (Q-1) = 0 -> every T^Q, T^W, T^P is 0
TW_bg = sp.simplify(W.subs(p, 0))
check("b clock-sector stress on the background: W(0) = 0, F(0) = 0, (Q-1)^2 = 0",
      TW_bg == 0 and Fsmall.subs(Pi, 0) == 0)
E4 = sp.simplify(Gmn + Lam * g)
sol = sp.solve(sp.Eq(E4[0, 0], 0), Lam)
check("b E4 on de Sitter: Lambda = 3 H^2, the only condition", sol == [3 * H**2], str(sol))
check("b E4 spatial components vanish at Lambda = 3 H^2",
      all(sp.simplify(E4[i, i].subs(Lam, 3 * H**2)) == 0 for i in range(1, 4)))
check("b E2 on the background: W'(0) = 0 so A = 0 is consistent for every a0",
      sp.simplify(sp.diff(Wtrue, p).subs(p, 0)) == 0)
bg_symbols = set().union(*[e.free_symbols for e in [E4.subs(Lam, 3 * H**2)]])
check("b background conditions contain none of a0, b, mu_K, gamma_L",
      not ({a0, b, muK, gam} & (bg_symbols | set(sp.Matrix(sol).free_symbols))))

# (e) quadratic action about the background: Hessian in (p, A, Pi, Q) at 0 is a0-free and b-free (map T_s: a0 -> s a0)
q = sp.symbols("q", real=True)
Lsec = PA - W - gam * Fsmall + muK**2 * (Q - 1) ** 2 / (2 * K)
vars2 = [p, Pi, Q]
Hm = sp.Matrix(3, 3, lambda i, j: sp.diff(Lsec, vars2[i], vars2[j]).subs({p: 0, Pi: 0, Q: 1}))
Hm = sp.simplify(Hm)
check("e quadratic Hessian of the clock sector about the background is free of a0 and b",
      not ({a0, b} & Hm.free_symbols), str(Hm))
check("e quadratic Hessian is free of Lambda (no mixing of the vacuum into the law's quadratic order)",
      Lam not in Hm.free_symbols)
s = sp.symbols("s", positive=True)
check("e T_s: the quadratic Lagrangian is invariant under a0 -> s a0 (Lambda, b, mu_K fixed)",
      sp.simplify(Hm.subs(a0, s * a0) - Hm) == sp.zeros(3, 3))

# (d) static weak branch with Lambda: g mu(g/a0) = G M / r^2 - Lambda r / 3 (Lambda inside the law's source), and
#     the alternative placement (Lambda outside mu). Existence for every (a0, Lambda, M): x|x|/(1+|x|) is a monotone bijection.
X = sp.symbols("X", real=True)
h = X * sp.Abs(X) / (1 + sp.Abs(X))
dh_pos = sp.simplify(sp.diff(X**2 / (1 + X), X))
check("d the law's flux function x mu(x) = x^2/(1+x) has derivative (x^2+2x)/(1+x)^2 >= 0 (monotone on x >= 0)",
      sp.simplify(dh_pos - (X**2 + 2 * X) / (1 + X) ** 2) == 0)
check("d it is unbounded (a bijection [0, inf) -> [0, inf)): limit x->inf of x mu(x) = inf",
      sp.limit(X**2 / (1 + X), X, sp.oo) == sp.oo)
# explicit inverse: g = (y + sqrt(y^2 + 4 a0 y))/2 for source y >= 0; residual 0 for symbolic a0, any y
y = sp.symbols("y", positive=True)
gsol = (y + sp.sqrt(y**2 + 4 * a0 * y)) / 2
check("d explicit solution g = (y + sqrt(y^2 + 4 a0 y))/2 of g^2/(a0+g) = y for every a0 > 0, y > 0",
      sp.simplify(gsol**2 / (a0 + gsol) - y) == 0)
GM, r = sp.symbols("GM r", positive=True)
ysrc = GM / r**2 - Lam * r / 3
check("d the source with Lambda contains a0 nowhere; turnaround r_t = (3 GM/Lambda)^(1/3) is a0-free",
      a0 not in ysrc.free_symbols and sp.simplify(ysrc.subs(r, (3 * GM / Lam) ** sp.Rational(1, 3))) == 0)

# (b') Noether / Bianchi: the Lambda stress -rho g is divergence-free for constant Lambda on an arbitrary diagonal metric
f1, f2, f3, f4 = [sp.Function(nm)(t, xx) for nm in ("f1", "f2", "f3", "f4")]
gg = sp.diag(-sp.exp(2 * f1), sp.exp(2 * f2), sp.exp(2 * f3), sp.exp(2 * f4))
gi = gg.inv()
Gm = [[[sum(gi[i, l] * (sp.diff(gg[l, j], coords[k]) + sp.diff(gg[l, k], coords[j]) - sp.diff(gg[j, k], coords[l]))
            for l in range(n)) / 2 for k in range(n)] for j in range(n)] for i in range(n)]
# nabla_m (Lam g^{mn}) = Lam nabla_m g^{mn} = 0 by metric compatibility: check d_m g^{mn} + Gam^m_{ml} g^{ln} + Gam^n_{ml} g^{ml}
div = [sp.simplify(sum(sp.diff(gi[m, nn], coords[m]) + sum(Gm[m][m][l] * gi[l, nn] + Gm[nn][m][l] * gi[m, l]
                                                          for l in range(n)) for m in range(n))) for nn in range(n)]
check("b' Bianchi: nabla_m (Lambda g^mn) = 0 identically (no integrability condition on Lambda)", all(d == 0 for d in div))

# (f) the terms that WOULD link a0 and Lambda (information; graded by their ledger rows)
print("INFO terms that would link them, with the ledger row that already graded each:")
for line in [
    "a0 promoted to a four-form field strength, a0 = beta sqrt(G)|q|: kappa^2 = 2 beta^2/(Z + 2 b beta^2), free ratio (K208)",
    "a multiplier enforcing F = 4 a0^2 - G rho_L: imposed, the target written in (K532; SLOT W = 4, K010/K014)",
    "a vacuum-energy condition on the law's own potential (J(0) = Lambda): free zero mode or kappa ~ 1 (K205, KAV1 R1/R2)",
    "a global sequestering constraint <L_phi> = rho_Lambda: five orders short (K206)",
    "a0 following an evolving dark-energy field: G0 FAILS (AZT1: E1/A0Z1, E2/C'')",
    "one scale for W and F, b = r a0^2/K: candidate C6 of this lane",
]:
    print("  -", line)

print()
if fails:
    print(f"C1 VAR: {len(fails)} FAIL line(s): {fails}")
    sys.exit(1)
print("C1 VAR: all lines PASS. No equation, constraint or identity of the action relates a0 to Lambda or b.")
print("WORD: KILLED (independent constants): kappa drops out of every equation; KAV1 R3 reproduced.")

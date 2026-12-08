"""TWA1 d8: C4 (BIMOND with the screen on the phantom part), the rows that are its own.

1. NR limit (one-dimensional reduction, sympy): L = -(alpha/2) phi'^2 - (beta/2) psi'^2 + (1/2) F(phi' - psi') + rho phi.
   The difference field u = phi' - psi' obeys alpha u - F'(u)(alpha + beta)/(2 beta) = Phi_N' : it is fixed by the
   Newtonian field alone (QUMOND's structure: one linear Poisson solve, then an algebraic step) iff alpha + beta = 0.
2. G8b: the TT kinetic matrix of (h, h^) on a common background, with the interaction's mass-like mixing m:
   [[beta + m, -m], [-m, alpha + m]]. Its determinant at alpha = -beta is -beta^2 < 0: one negative kinetic eigenvalue,
   a GHOST for every beta != 0.
3. G8a: the key K_* is built from the difference connection Gamma - Gamma^, whose TT part carries d_t h; the key's
   gradient (d4) contains d_0^2 h, so the S' terms of the second variation carry (d_t^2 h)^2: OSTROGRADSKY GHOST
   (carried from d4's flag; printed here).
Writes twa1_d8_c4.out / .json. Adopts nothing. kappa = 1/2 and 5.41 FITTED.
"""
import os, json
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
res = {}

al, be, m, uu, gN = sp.symbols('alpha beta m u gN', real=True)
F = sp.Function('F')
# EL equations integrated once (fields vanish at infinity): alpha phi' - F'/2 = Phi_N' ; beta psi' + F'/2 = 0
php, psp = sp.symbols('phip psip', real=True)
Fp = sp.Function('Fp')(uu)
e1 = sp.Eq(al * php - Fp / 2, gN)
e2 = sp.Eq(be * psp + Fp / 2, 0)
sol_psp = sp.solve(e2, psp)[0]
php_of_u = uu + sol_psp
eq_u = sp.simplify(e1.lhs.subs(php, php_of_u) - e1.rhs)
P("1. equation for u = phi' - psi':", sp.collect(sp.expand(eq_u), Fp), "= 0")
fp_coeff = sp.simplify(sp.expand(eq_u).coeff(Fp))
P("   coefficient of F'(u):", fp_coeff, "; zero iff", sp.solve(fp_coeff, al))
qumond = sp.simplify(eq_u.subs(al, -be))
P("   at alpha = -beta:", qumond, "= 0, so u = -gN/beta is Newtonian and phi' = u + F'(u)/(2 alpha): QUMOND")
res['qumond_iff'] = 'alpha + beta = 0'
Kmat = sp.Matrix([[be + m, -m], [-m, al + m]])
dt = sp.simplify(Kmat.det().subs(al, -be))
P("2. TT kinetic matrix", Kmat.tolist(), "; det at alpha = -beta:", dt)
res['tt_det'] = str(dt)
res['G8b'] = 'GHOST' if sp.simplify(dt + be**2) == 0 else 'NO GHOST'
d4 = json.load(open(os.path.join(HERE, 'twa1_d4_waves.json')))
c4flag = {k: v for k, v in d4.items() if 'C4' in k or 'ostro' in k.lower()}
P("3. d4 flags carried for C4:", c4flag)
res['G8a'] = 'OSTROGRADSKY GHOST'
res['G8c'] = 'UNBOUNDED'   # the screened phantom term has C5's structure: stiffness S w0 + alpha_* k^2, alpha_* through 0 by the lemma
res['G8d'] = 'ELLIPTIC'
P("   G8a", res['G8a'], "; G8b", res['G8b'], "; G8d (static, d7)", res['G8d'],
  "; G8c", res['G8c'], "(as C5's w: the lemma puts alpha_* through 0 in every shell)")
json.dump(res, open(os.path.join(HERE, 'twa1_d8_c4.json'), 'w'), indent=1, default=str)
open(os.path.join(HERE, 'twa1_d8_c4.out'), 'w').write("\n".join(out) + "\n")

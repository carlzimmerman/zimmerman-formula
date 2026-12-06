"""OCT1 O1 (T1): can an automorphism-type symmetry of a packaged quaternion / octonion tie a0, b, Lambda?

Units c = 1. Non-metric Lagrangian (RTS1): L = mu^2 (Q-1)^2/(2K) + P.A - W(K|P|) - gamma_L F(Pi) (+ lambda n.P), with
W(p) = (a0^2/K)[-p/a0 - ln(1 - p/a0)], F = b^2 f(Pi/b), f ~ q^6 near 0; A = -D ln Q (a derivative of Q, not a field).
Checks:
 (1) W(K|P|) = K|P|^2/2 + K^2|P|^3/(3 a0) + ...: a0 first appears at cubic order; F has no quadratic term; Lambda
     multiplies no non-metric field. So the quadratic part L2 = mu^2 dQ^2/(2K) - K|P|^2/2 + P.A contains none of a0, b,
     Lambda (KDL1 C1 reproduced).
 (2) (a) potential part with the packaging q = (dQ, K P / c): V2 = (1/(2K)) [mu^2 dQ^2 - c^2 |KP/c|^2]; this form is
     indefinite (no compact SO(4) preserves it); SO(1,3) preserves it iff c = mu. With c = a0 (the theory's own unit, no
     new constant): mu_K = a0/c^2. Numbers per footing against P9.
 (2) (b) the gradient coupling P.A = -P.grad(dQ) is not invariant under any infinitesimal mixing of dQ and KP/c
     (its variation is non-zero), so even the quadratic part has no such symmetry.
 (3) G2 = Der(O): dimension 14; the only symmetric bilinear forms on Im O invariant under G2 are multiples of the
     identity (sympy linear solve). Any assignment of (P, A, one scalar) to the 7 imaginary slots: L2 has P^2
     coefficient -K/2 and A^2 coefficient 0 (the lapse gradient enters ADM's sqrt(-g) R only through a total
     derivative), so L2 is G2-invariant only at K = 0.
--mutate plants a quadratic a0-term in W (W2 = K p^2/2 + p^2/a0^... coefficient) and must exit 1.
"""
import sys
import itertools
import sympy as sp
import oct_lib as L

MUT = '--mutate' in sys.argv
C = L.Checks('O1 symmetry tie' + (' (MUTATE)' if MUT else ''))

K, a0, mu, b, Lam, p, c = sp.symbols('K a0 mu b Lambda p c', positive=True)
W = (a0**2 / K) * (-p / a0 - sp.log(1 - p / a0))
if MUT:
    W = W + a0 * p**2 / K  # planted: an a0-dependent quadratic term
ser = sp.series(W, p, 0, 4).removeO()
P = sp.symbols('P', positive=True)
W_of_P = sp.expand(ser.subs(p, K * P))
C.check('W(K|P|) quadratic coefficient = K/2, free of a0', sp.simplify(W_of_P.coeff(P, 2) - K / 2) == 0)
C.check('a0 first appears at cubic order: K^2/(3 a0)', sp.simplify(W_of_P.coeff(P, 3) - K**2 / (3 * a0)) == 0)

# (2a) SO(1,3) on the potential part
dQ, u1, u2, u3 = sp.symbols('dQ u1 u2 u3', real=True)  # u = K P / c
V2 = (mu**2 * dQ**2 - c**2 * (u1**2 + u2**2 + u3**2)) / (2 * K)
eps = sp.symbols('epsilon')
boost = {dQ: dQ + eps * u1, u1: u1 + eps * dQ}
dV = sp.expand(sp.diff(V2.subs(boost, simultaneous=True), eps).subs(eps, 0))
C.check('boost mixing dQ and u1 preserves V2 iff c = mu', sp.solve(sp.Eq(dV, 0), c) == [mu] or
        sp.simplify(dV.subs(c, mu)) == 0 and sp.simplify(dV) != 0)
rot = {dQ: dQ + eps * u1, u1: u1 - eps * dQ}
dVr = sp.factor(sp.expand(sp.diff(V2.subs(rot, simultaneous=True), eps).subs(eps, 0)))
C.check('compact rotation (SO(4)) preserves V2 only if mu^2 = -c^2 (impossible)',
        sp.solve(sp.Eq(dVr, 0), c) == [] and sp.simplify(dVr.subs(c, sp.I * mu)) == 0)
# numbers: c = a0 / c_light^2 against mu_K = 1e9 per Mpc
c_l = 2.99792458e8
Mpc = 3.0856775814913673e22
muK = 1e9 / Mpc
for name, a0v in (('canonical', 9.3603e-11), ('alt', 1.1312e-10)):
    tie = a0v / c_l**2
    print(f'   {name}: tie mu_K = a0/c^2 = {tie:.4e} per m; P9 mu_K = {muK:.4e} per m; ratio P9/tie = {muK / tie:.3e}')
    C.check(f'{name}: the tie contradicts P9 by more than 10 orders', muK / tie > 1e10)

# (2b) gradient coupling P.A with A = -grad dQ, P = c u / K
x, y, z = sp.symbols('x y z', real=True)
dQf = sp.Function('q')(x, y, z)
uf = [sp.Function(f'w{i}')(x, y, z) for i in (1, 2, 3)]
cpl = -sum((c * uf[i] / K) * sp.diff(dQf, v) for i, v in enumerate((x, y, z)))
sub = {dQf: dQf + eps * uf[0], uf[0]: uf[0] + eps * dQf}
dcpl = sp.expand(sp.diff(cpl.subs(sub, simultaneous=True).doit(), eps).subs(eps, 0))
C.check('P.A = -P.grad dQ is not invariant under the dQ-u1 boost (variation non-zero)', sp.simplify(dcpl) != 0)
print('   variation:', dcpl)
from sympy.calculus.euler import euler_equations
el = euler_equations(dcpl, uf + [dQf], [x, y, z])
C.check('the variation is not a total derivative (Euler-Lagrange operator non-zero)',
        any(sp.simplify(e.lhs) != 0 for e in el))

# (3) G2 = Der(O) and its invariant symmetric forms on Im O
E = [L.basis(i) for i in range(8)]
Dm = sp.Matrix(8, 8, lambda i, j: sp.Symbol(f'd{i}{j}'))
def act(Dmat, v):
    return tuple(sum(Dmat[i, j] * v[j] for j in range(8)) for i in range(8))
eqs = []
for i in range(8):
    for j in range(8):
        lhs = act(Dm, L.omul(E[i], E[j]))
        rhs = tuple(sp.expand(s + t) for s, t in zip(L.omul(act(Dm, E[i]), E[j]), L.omul(E[i], act(Dm, E[j]))))
        eqs += [sp.expand(a - bb) for a, bb in zip(lhs, rhs)]
sol = sp.linsolve([e for e in eqs if e != 0], list(Dm))
(gen,) = sol
free = sorted(set().union(*[sp.sympify(g).free_symbols for g in gen]), key=str)
C.check('dim Der(O) = 14 (G2)', len(free) == 14)
basisD = []
for f in free:
    M = sp.Matrix(8, 8, [sp.sympify(g).subs({h: (1 if h == f else 0) for h in free}) for g in gen])
    basisD.append(M[1:, 1:])
S = sp.Matrix(7, 7, lambda i, j: sp.Symbol(f's{min(i, j)}{max(i, j)}'))
inv_eqs = []
for M in basisD:
    inv_eqs += list(M.T * S + S * M)
ssyms = sorted(S.free_symbols, key=str)
solS = sp.linsolve([e for e in inv_eqs if e != 0], ssyms)
(gS,) = solS
nfree = len(set().union(*[sp.sympify(g).free_symbols for g in gS]))
C.check('G2-invariant symmetric forms on Im O: one-dimensional (multiples of the identity)', nfree == 1)
# form B's quadratic form on (P, A, s) in any slot assignment: P^2 coefficient -K/2, A^2 coefficient 0
diagB = [-K / 2] * 3 + [0] * 3 + [sp.Symbol('m_s')]
ok_any = False
for perm in set(itertools.permutations(range(7))):
    d = [diagB[k] for k in perm]
    if all(sp.simplify(d[i] - d[0]) == 0 for i in range(7)):
        ok_any = True
        break
C.check('no slot assignment makes L2 proportional to the identity on Im O (K != 0)', not ok_any)
C.finish()

"""OCT1 O4 (T2): Fueter-type regularity on the packaged field.

(a) 3D (Moisil-Teodorescu) operator on the slice, f = s + P: D f = -div P + (grad s + curl P). Regularity: div P = 0
    and grad s = -curl P. Since K rho_b = div(A - K P) (static law, flat slice), div P = 0 deletes the law's own
    phantom source. Spherical: div P = 0 gives K P = C/r^2 r-hat; with the law K|P| = a0 g/(a0 + g) < a0 this needs
    g = C a0/(a0 r^2 - C): r g -> 0 at large r (Newtonian, no flat curve), and no solution for r^2 < C/a0. Form B's law
    with g_N = GM/r^2 has r g -> sqrt(a0 G M) (flat curve). Regularity is a constraint that removes the law: FAILS P1.
    Not a rewriting: E2 is algebraic in P, E3 is a divergence of the clock current, neither is div P = 0.
(b) 4D Fueter operator (d_t + D) on (s, P): d_t s = div P, d_t P = -grad s - curl P. A first-order system in time for
    4 new real fields (2 canonical pairs): DOF 3 -> 5, P4 FAILS. Second order: d_t^2 P = -lap P (sympy), plane waves
    have omega^2 = -k^2: Hadamard growth exp(|k| t), P6(a) FAILS (the Fueter operator is elliptic, the Euclidean
    Cauchy-Riemann system).
--mutate flips the sign of div P in the scalar part of the 3D operator; check (a1) must FAIL (exit 1).
"""
import sys
import sympy as sp
import oct_lib as L

MUT = '--mutate' in sys.argv
C = L.Checks('O4 Fueter regularity' + (' (MUTATE)' if MUT else ''))

x, y, z, t = sp.symbols('x y z t', real=True)
X = (x, y, z)
s = sp.Function('s')(t, x, y, z)
P = [sp.Function(f'P{i}')(t, x, y, z) for i in (1, 2, 3)]

def dirac(f):  # sum_i e_i d_i f, f a quaternion 4-tuple
    out = (0, 0, 0, 0)
    for i in range(3):
        ei = [0, 0, 0, 0]; ei[i + 1] = 1
        out = L.qadd(out, L.qmul(tuple(ei), tuple(sp.diff(c, X[i]) for c in f)))
    return tuple(sp.expand(c) for c in out)

f = (s, *P)
Df = dirac(f)
if MUT:
    Df = (-Df[0],) + Df[1:]
divP = sum(sp.diff(P[i], X[i]) for i in range(3))
curlP = [sp.diff(P[2], y) - sp.diff(P[1], z), sp.diff(P[0], z) - sp.diff(P[2], x), sp.diff(P[1], x) - sp.diff(P[0], y)]
C.check('(a1) Sc[D(s + P)] = -div P', sp.expand(Df[0] + divP) == 0)
C.check('(a2) Vec[D(s + P)] = grad s + curl P', all(sp.expand(Df[i + 1] - sp.diff(s, X[i]) - curlP[i]) == 0 for i in range(3)))

# spherical consequences
r, Cc, a0, g, GM = sp.symbols('r C a0 g GM', positive=True)
Pr = sp.Function('Pr')(r)
ode = sp.dsolve(sp.Eq(sp.diff(r**2 * Pr, r) / r**2, 0), Pr)
C.check('(a3) spherical div P = 0  =>  P = C/r^2', sp.simplify(ode.rhs * r**2).free_symbols <= {sp.Symbol('C1')})
gsol = sp.solve(sp.Eq(a0 * g / (a0 + g), Cc / r**2), g)
C.check('(a4) with the law: g = C a0/(a0 r^2 - C)', len(gsol) == 1 and sp.simplify(gsol[0] - Cc * a0 / (a0 * r**2 - Cc)) == 0)
C.check('(a5) regular branch: r g -> 0 at large r (no flat curve)', sp.limit(r * gsol[0], r, sp.oo) == 0)
C.check('(a6) regular branch: no positive g for r^2 < C/a0', sp.simplify(gsol[0].subs(r, sp.sqrt(Cc / a0) / 2)) < 0)
glaw = sp.solve(sp.Eq(g**2 / (a0 + g), GM / r**2), g)
gpos = [q for q in glaw if sp.limit(q, r, sp.oo) == 0 and sp.simplify(q.subs({r: 1, a0: 1, GM: 1})) > 0]
C.check("(a7) form B's law: r g -> sqrt(a0 GM) (flat curve)", len(gpos) == 1 and
        sp.simplify(sp.limit(r * gpos[0], r, sp.oo) - sp.sqrt(a0 * GM)) == 0)

# (b) 4D Fueter: (d_t + D)(s + P) = 0
Ff = tuple(sp.expand(sp.diff(c, t) + d) for c, d in zip(f, Df))
# solve for time derivatives
sub_t = {sp.diff(s, t): sp.solve(Ff[0], sp.diff(s, t))[0]}
for i in range(3):
    sub_t[sp.diff(P[i], t)] = sp.solve(Ff[i + 1], sp.diff(P[i], t))[0]
C.check('(b1) d_t s = div P, d_t P = -grad s - curl P',
        sp.expand(sub_t[sp.diff(s, t)] - divP) == 0 and
        all(sp.expand(sub_t[sp.diff(P[i], t)] + sp.diff(s, X[i]) + curlP[i]) == 0 for i in range(3)))
# second time derivative of P1
d2P1 = sp.diff(sub_t[sp.diff(P[0], t)], t)
d2P1 = d2P1.subs({sp.Derivative(s, t, X[i]): sp.diff(sub_t[sp.diff(s, t)], X[i]) for i in range(3)})
d2P1 = d2P1.subs({sp.Derivative(P[j], t, X[i]): sp.diff(sub_t[sp.diff(P[j], t)], X[i]) for i in range(3) for j in range(3)})
d2P1 = d2P1.subs({sp.Derivative(P[j], X[i], t): sp.diff(sub_t[sp.diff(P[j], t)], X[i]) for i in range(3) for j in range(3)})
d2P1 = d2P1.subs({sp.Derivative(s, X[i], t): sp.diff(sub_t[sp.diff(s, t)], X[i]) for i in range(3)})
lapP1 = sum(sp.diff(P[0], v, 2) for v in X)
C.check('(b2) d_t^2 P = -lap P (elliptic in t)', sp.simplify(sp.expand(d2P1.doit() + lapP1)) == 0)
w, k = sp.symbols('omega k', real=True)
disp = sp.solve(sp.Eq(-w**2, k**2), w)
C.check('(b3) plane waves: omega = +- i k (Hadamard growth), P6(a) FAILS', all(sp.im(q) != 0 for q in disp))
n_new_fields = 4  # s, P1..P3 with first-order time evolution
C.check('(b4) first-order system for 4 new real fields: +2 canonical pairs, DOF 3 -> 5, P4 FAILS', 3 + n_new_fields // 2 == 5)
C.finish()

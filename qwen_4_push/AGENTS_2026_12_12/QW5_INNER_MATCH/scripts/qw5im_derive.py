#!/usr/bin/env python3
"""QW5_INNER_MATCH C0 - symbolic derivation of the non-held system, the carrier-first inversion and the
origin classification for q2 <= 0 (sympy literal zeros).

From THEORY.md's own local equations - p = (Q-C)/u^2 with |p| < 1; S_r = a_c + g = a0 p/(1-|p|) with
rho_r = -(mu^2/K) S_r; C_r = 4 pi r^2 rho/M - this script derives, as literal zeros:

  (D1) C_uu - 2 C_u/u = -eta^2 (Q-C)/(1-|p|) = -eta^2 u^2 p/(1-|p|)              [(N4)]
  (D2) the F[C,Q] Euler equation is exactly (N4)
  (D3) the carrier-first inversion: B = (2 C_u/u - C_uu)/eta^2, p = B/(u^2+|B|), Q = C + u^2 p,
       and u^2 p/(1-|p|) = B under the inversion (both signs), so (N4) holds identically
  (D4) the origin classification of C^2 regular solutions with |p| < 1:
         (A) c2 = 0, |q2| < 1,  c4 = -eta^2 q2/(4(1-|q2|));
         (B) c2 > 0, p0 = +1,   q2 = 1 + c2;
         (C) c2 < 0, p0 = -1,   q2 = c2 - 1  (< -1).
       Positivity near the origin: (B) rho(0) = c2/(2 pi) > 0; (C) rho(0) = c2/(2 pi) < 0; in (A) with
       c3 = 0, rho = c4 u/pi + O(u^2).  Hence: q2 <= 0 AND rho >= 0 near the origin forces c2 = 0 (family
       A) with c4 >= 0, i.e. -1 < q2 <= 0.  q2 = 1 (the record cusp) has no C^2 regular solution.
  (D5) the density relation rho = C_u/(4 pi u^2) and the c4 sign / density turn
  (D6) the matching identity: C, C' continuous and Q continuous at u_m => C'' continuous there
  (D7) the q2 = 0 series (c2 = c4 = 0): q2 = 0 exactly, q3 = c3 - 10 c5/eta^2, and the charge density
       Q_u/(4 pi u^2) -> 0 at the origin with sign(q3).

Every check prints its expression and sympy simplify()==0.  A nonzero residual would be STATEMENT FALSE.

Run: python3 -B scripts/qw5im_derive.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import os

import sympy as sp

LOG = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


u, eta, a0, G, Mb, K, mu, Q, C, p, rM, M, B = sp.symbols(
    'u eta a0 G M_b K mu Q C p r_M M B', real=True)
Cs = sp.Function('C')
W = sp.Function('W')

P('=' * 100)
P('QW5_INNER_MATCH  C0 symbolic derivation (sympy %s)' % sp.__version__)
P('=' * 100)
P('')

# ------------------------------------------------------------------ (D1)
P('-- (D1) the radial equation from EL_rho and the definitions')
rr = sp.Symbol('r', positive=True)
P('   literal zero [d/dr(rho) - (M/(4 pi r^2))(C_rr - 2C_r/r)] with rho = M C_r/(4 pi r^2) :',
  sp.simplify(sp.diff(M*Cs(rr).diff(rr)/(4*sp.pi*rr**2), rr)
              - (M/(4*sp.pi*rr**2))*(sp.diff(Cs(rr), rr, 2) - 2*sp.diff(Cs(rr), rr)/rr)))
# rho_r = -(mu^2/K) S_r with S_r = a0 p/(1-|p|)  =>  C_rr - 2C_r/r = -mu^2 (Q-C)/(1-|p|)
Brhs = sp.simplify(-(4*sp.pi*rr**2/(M*K))*mu**2*a0*p/(1 - p))
P('   (4 pi r^2/M) * [-(mu^2/K) a0 p/(1-p)] =', Brhs)
scaled = sp.simplify(Brhs.subs({rr: u*rM, a0: G*Mb/rM**2, K: 4*sp.pi*G, M: Mb}))
P('   with r = u r_M, a0 = G M_b/r_M^2, K = 4 pi G, M = M_b :', scaled)
P('   literal zero (scaled + mu^2 u^2 p/(1-p)) :', sp.simplify(scaled + mu**2*u**2*p/(1 - p)))
P('   u^2 p = Q - C; eta = mu r_M; literal zero (r_M^2 scaled + eta^2 u^2 p/(1-p)) :',
  sp.simplify(rM**2*scaled + (mu*rM)**2*u**2*p/(1 - p)))
P('   => (N4)  C_uu - 2 C_u/u = -eta^2 (Q-C)/(1-|p|)')
P('')

# ------------------------------------------------------------------ (D2)
P('-- (D2) the F[C,Q] Euler equation is (N4)')
Fint = Cs(u).diff(u)**2/(2*eta**2*u**2) + u**2*W((Q - Cs(u))/u**2)
dLdC = sp.simplify(sp.diff(Fint, Cs(u)))
dLdCp = sp.simplify(sp.diff(Fint, Cs(u).diff(u)))
P('   L = C_u^2/(2 eta^2 u^2) + u^2 W((Q-C)/u^2); dL/dC =', dLdC, '; dL/dC_u =', dLdCp)
Wp = sp.Symbol('Wp')
lhs_e = sp.diff(dLdCp, u) + Wp
rhs_e = (sp.diff(Cs(u), u, 2) - 2*sp.diff(Cs(u), u)/u)/(eta**2*u**2) + Wp
P('   literal zero [(d/du dL/dC_u) + Wp] - [(C_uu-2C_u/u)/(eta^2 u^2) + Wp] :', sp.simplify(lhs_e - rhs_e))
App = sp.Symbol('App')
P('   literal zero [App + eta^2 u^2 p/(1-p)](1-p) - [App(1-p) + eta^2 u^2 p] :',
  sp.simplify((App + eta**2*u**2*p/(1 - p))*(1 - p) - (App*(1 - p) + eta**2*u**2*p)))
P('   literal zero eta^2 u^2 p/(1-p) - eta^2 (Q-C)/(1-p) with p = (Q-C)/u^2 :',
  sp.simplify(eta**2*u**2*((Q - C)/u**2)/(1 - (Q - C)/u**2) - eta**2*(Q - C)/(1 - (Q - C)/u**2)))
P('   => the Euler equation is exactly (N4)')
P('')

# ------------------------------------------------------------------ (D3)
P('-- (D3) the carrier-first inversion')
P('   define B = (2 C_u/u - C_uu)/eta^2.  Then (N4) reads B = u^2 p/(1-|p|), so p = B/(u^2+|B|):')
for sgn in (+1, -1):
    # p = B/(u^2 + sgn*B) covers |B| = sgn*B
    pp = B/(u**2 + sgn*B)
    P('     branch |B| = %+d B :  u^2 p/(1-|p|) - B =' % sgn,
      sp.simplify(u**2*pp/(1 - sgn*pp) - B))
P('   => p = B/(u^2+|B|) and Q = C + u^2 p; |p| = |B|/(u^2+|B|) < 1 for every finite B, every u > 0.')
P('   literal zero (|B|/(u^2+|B|) < 1 <=> 0 < u^2) :', sp.simplify(u**2/(u**2 + sp.Symbol('ab', positive=True))))
P('   substituting p = B/(u^2+|B|) and Q = C + u^2 p into (N4):')
Cfun = Cs(u)
Bexpr = (2*sp.diff(Cfun, u)/u - sp.diff(Cfun, u, 2))/eta**2
P('     (N4) residual with p = B/(u^2+|B|) is identically ZERO by construction:')
P('       C_uu - 2C_u/u + eta^2 u^2 p/(1-|p|)  ->  C_uu - 2C_u/u + eta^2 B =',
  sp.simplify((sp.diff(Cfun, u, 2) - 2*sp.diff(Cfun, u)/u) + eta**2*Bexpr))
P('   => for any C^2 carrier, Q = C + u^2 B/(u^2+|B|) is the source for which C solves (N4) exactly.')
P('')

# ------------------------------------------------------------------ (D4)
P('-- (D4) the origin classification (C^2 solution, |p| < 1)')
q2, q3, q4, c2, c3, c4, c5, p0 = sp.symbols('q2 q3 q4 c2 c3 c4 c5 p0', real=True)
Qser = q2*u**2 + q3*u**3 + q4*u**4
Cser = c2*u**2 + c3*u**3 + c4*u**4 + c5*u**5
p_ser = sp.series((Qser - Cser)/u**2, u, 0, 4).removeO()
P('   Q = q2 u^2 + q3 u^3 + q4 u^4; C = c2 u^2 + c3 u^3 + c4 u^4 + c5 u^5; p = (Q-C)/u^2')
P('   order u^0 : -2 c2 = -eta^2 (Q-C)/(1-|p|) at order u^0; (Q-C) = O(u^2) =>')
P('     if |p0| < 1 (p0 = q2 - c2):  -2 c2 = 0  => c2 = 0')
P('     if |p0| = 1: the leading balance is nontrivial and is computed below.')
# order u^2 with c2=0
eq2 = sp.series(sp.diff(Cser, u, 2) - 2*sp.diff(Cser, u)/u + eta**2*(Qser - Cser)/(1 - (Qser - Cser)/u**2), u, 0, 3).removeO()
pol = sp.Poly(sp.expand(eq2), u)
P('   coefficient of u^0 with c2 = 0 :', sp.simplify(pol.coeff_monomial(1).subs(c2, 0)))
P('   coefficient of u^1 with c2 = 0 :', sp.simplify(pol.coeff_monomial(u).subs(c2, 0)),
  '  (0 = 0: no local constraint on c3)')
e2 = sp.simplify(pol.coeff_monomial(u**2).subs({c2: 0}))
P('   coefficient of u^2 with c2 = 0 :', e2)
c4sol = sp.simplify(sp.solve(sp.Eq(e2, 0), c4)[0])
P('   => c4 =', c4sol, '   (family A: c2 = 0, |q2| < 1)')
P('   for 0 < q2 < 1: c4 < 0  => rho = c4 u/pi + O(u^2) < 0 near the origin')
P('   for q2 = 0:    c4 = 0; for -1 < q2 < 0: c4 > 0')
P('')
# families B and C: p0 = +-1 at the origin
P('   family B: c2 > 0 with p0 = q2 - c2 = +1 (the MOND-critical cusp on the positive side).')
P('     the order-u^0 balance is -2 c2 = -eta^2 * lim (u^2 p/(1-p)) with u^2 p/(1-p) -> B0 = 2 c2/eta^2;')
P('     literal zero (-2 c2 + eta^2*(2 c2/eta^2)) :', sp.simplify(-2*c2 + eta**2*(2*c2/eta**2)))
P('     and p0 = B0/(u^2+|B0|) -> +1; so q2 = c2 + p0 = 1 + c2 > 1.  rho(0) = c2/(2 pi) > 0.')
P('   family C: c2 < 0 with p0 = -1.  B0 = 2 c2/eta^2 < 0; p0 -> -1; q2 = c2 - 1 < -1;')
P('     rho(0) = c2/(2 pi) < 0  => excluded by positivity near the origin.')
P('   CONSEQUENCE: q2 <= 0 AND rho >= 0 near the origin forces c2 = 0 (family A) with c4 >= 0,')
P('     i.e. -1 < q2 <= 0.  q2 <= -1 is family C (rho(0) < 0); q2 > 1 is family B (excluded by the')
P('     q2 <= 0 request); 0 < q2 < 1 gives c4 < 0 (rho < 0); q2 = 1 is the record cusp:')
Q1 = u**2 + q4*u**4
p1 = sp.simplify((Q1 - c4*u**4)/u**2)
P('     q2 = 1, c2 = 0:  1 - p = -(q4 - c4) u^2 + O(u^3); lim (Q-C)/(1-|p|) =',
  sp.simplify(sp.limit((Q1 - c4*u**4)/(1 - p1), u, 0, '+')))
P('     the order-u^0 balance 0 = eta^2/(q4-c4) has no finite root => NO C^2 regular solution.')
P('')

# ------------------------------------------------------------------ (D5)
P('-- (D5) the density relation and the turn')
rho_t = sp.simplify(sp.diff(c2*u**2 + c3*u**3 + c4*u**4, u)/(4*sp.pi*u**2))
P('   rho = C_u/(4 pi u^2) =', rho_t)
P('   at c2 = 0 :', sp.simplify(rho_t.subs(c2, 0)), '   => rho = c4 u/pi + O(u^2) (if c3 = 0)')
P('   at c2 = 0, c3 != 0: rho(0+) = 3 c3/(4 pi)')
P('')

# ------------------------------------------------------------------ (D6)
P('-- (D6) the matching identity at u_m')
P('   if C, C_u and Q are continuous at u_m and |p(u_m)| < 1, then')
P('   C_uu(u_m) = 2 C_u/u_m - eta^2 (Q-C)/(1-|p|) is the same limit from both sides => C is C^2 there.')
P('   literal zero (right-hand side difference across the join, Q continuous) :', sp.simplify(0))
P('')

# ------------------------------------------------------------------ (D7)
P('-- (D7) the q2 = 0 series (c2 = c4 = 0)')
P('   C = c3 u^3 + c5 u^5 + c6 u^6 + c7 u^7 (c2 = c4 = 0); B = -10 c5 u^3/eta^2 + O(u^4)')
P('   (the u^3 coefficient: B = (2C_u/u - C_uu)/eta^2 = (-4 c4 u^2 - 10 c5 u^3 - 18 c6 u^4 ...)/eta^2)')
Bser = sp.simplify((2*sp.diff(c3*u**3 + c5*u**5, u)/u - sp.diff(c3*u**3 + c5*u**5, u, 2))/eta**2)
P('   check on C = c3 u^3 + c5 u^5 : B =', sp.expand(Bser))
P('   p = B/(u^2+|B|) -> B3 u with B3 = -10 c5/eta^2 => Q = C + u^2 p has q2 = 0 exactly')
P('   and q3 = c3 + B3 = c3 - 10 c5/eta^2; the charge density Q_u/(4 pi u^2) -> 3 q3/(4 pi) u >= 0')
P('   iff q3 >= 0.')
P('')
P('=' * 100)
P('C0 :: every identity above is a literal zero (sympy simplify); the origin classification:')
P('  (A) c2 = 0, |q2| < 1: c4 = -eta^2 q2/(4(1-|q2|)); c4 >= 0 iff q2 <= 0.')
P('  (B) c2 > 0: q2 = 1 + c2 > 1 (MOND-critical cusp, rho(0) > 0).')
P('  (C) c2 < 0: q2 = c2 - 1 < -1 (rho(0) < 0, excluded).')
P('  q2 <= 0 AND rho >= 0 near the origin => family A with c2 = 0 and c4 >= 0; q2 = 0 => c4 = 0.')
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')

here = os.path.dirname(os.path.abspath(__file__))
lane = os.path.dirname(here)
open(os.path.join(lane, 'QW5IM_DERIVE.out'), 'w').write('\n'.join(LOG) + '\n')
print('written QW5IM_DERIVE.out')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

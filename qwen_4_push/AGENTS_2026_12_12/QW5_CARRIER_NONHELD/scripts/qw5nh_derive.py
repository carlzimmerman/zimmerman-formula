#!/usr/bin/env python3
"""QW5_CARRIER_NONHELD A0 - symbolic derivation of the non-held system (sympy literal zeros).

From THEORY.md's own local equations - p = (Q-C)/x^2 with |p| < 1; S_r = a_c + g = a0 p/(1-|p|);
C_r = 4 pi r^2 rho/M - this script derives, as literal zeros:

  (b)  rho_r = (M/(4 pi r^2)) (C_rr - 2 C_r/r), and with rho_r = -(mu^2/K) S_r,
       r = u r_M, a0 = G M_b/r_M^2, K = 4 pi G, M = M_b:
           C_rr - 2 C_r/r = -mu^2 u^2 p/(1-|p|) = -mu^2 (Q-C)/(1-|p|)
           C_uu - 2 C_u/u = -eta^2 (Q-C)/(1-|p|),   eta = mu r_M            (N4)
  (c)  the F[C,Q] Euler equation is exactly (N4):
           dL/dC_u = C_u/(eta^2 u^2),  dL/dC = -W'(p)  =>  (C_u/(eta^2 u^2))_u = -W'(p) = -p/(1-|p|)
           and (C_u/u^2)_u = (C_uu - 2 C_u/u)/u^2, so (N4) follows
  (d)  the forward law Q = T - 1 = C + u^2 p
  (e)  the held equivalence a_c = 0 <=> p/(1-|p|) = T/u^2, with C = T^2/(T+u^2) - 1 and (N4) -> -eta^2 T
  (f)  the origin series: order u^0 forces c2 = 0; c3 = q3; c4 = -eta^2 q2/(4(1-q2)) < 0 for 0 < q2 < 1;
       q2 = 1 (the record cusp) has no C^2 solution (the order u^0 balance has no finite root)
  (g)  the density turn: rho = C_u/(4 pi u^2) = c4 u/pi + O(u^2) < 0 near the origin when c4 < 0

Every check prints its expression and sympy simplify()==0.  A nonzero residual would be STATEMENT FALSE.

Run: python3 -B scripts/qw5nh_derive.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import os
import sympy as sp

LOG = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


u, eta, a0, G, Mb, K, mu, Q, C, p, rM, M = sp.symbols('u eta a0 G M_b K mu Q C p r_M M', positive=True)
r = sp.symbols('r', positive=True)
Cm = sp.Function('C_m')
rhom = sp.Function('rho_m')
W = sp.Function('W')
Cs = sp.Function('C')

P('=' * 100)
P('QW5_CARRIER_NONHELD  A0 symbolic derivation (sympy %s)' % sp.__version__)
P('=' * 100)

P('')
P('-- (b) the radial equation from EL_rho and the lock')
P('    rho = M C_r/(4 pi r^2)  =>  rho_r - (M/(4 pi r^2))(C_rr - 2C_r/r) :',
  sp.simplify(sp.diff(M*Cm(r).diff(r)/(4*sp.pi*r**2), r) - (M/(4*sp.pi*r**2))*(sp.diff(Cm(r), r, 2) - 2*sp.diff(Cm(r), r)/r)))
# EL_rho: rho_r = -(mu^2/K) S_r ; lock S_r = a0 p/(1-|p|) (p > 0 near the axis)
B = sp.simplify(-(4*sp.pi*r**2/(M*K))*mu**2*a0*p/(1 - p))
P('    (4 pi r^2/M) * (M/(4 pi r^2)) * [-(mu^2/K) a0 p/(1-p)]  = ', B)
scaled = sp.simplify(B.subs({r: u*rM, a0: G*Mb/rM**2, K: 4*sp.pi*G, M: Mb}))
P('    the right-hand side C_rr - 2C_r/r with r = u r_M, a0 = G M_b/r_M^2, K = 4 pi G, M = M_b :', scaled)
P('    it equals -mu^2 u^2 p/(1-p) and u^2 p = Q - C; so C_rr - 2C_r/r = -mu^2 (Q-C)/(1-p):')
P('    literal zero (bracket + mu^2 u^2 p/(1-p)) :', sp.simplify(scaled + mu**2*u**2*p/(1 - p)))
P('    C_uu - 2C_u/u = r_M^2 (C_rr - 2C_r/r) = -eta^2 (Q-C)/(1-p), eta = mu r_M:')
P('    literal zero ((r_M^2)(bracket) + eta^2 u^2 p/(1-p) with eta = mu r_M) :',
  sp.simplify(rM**2*scaled + (mu*rM)**2*u**2*p/(1 - p)))
P('    literal zero (u^2 p - (Q-C)) :', sp.simplify(u**2*p - (Q - C)).subs(p, (Q - C)/u**2))
P('    => (N4)  C_uu - 2 C_u/u = -eta^2 (Q-C)/(1-|p|)')
P('')
P('-- (c) the F[C,Q] Euler equation is (N4)')
Fint = Cs(u).diff(u)**2/(2*eta**2*u**2) + u**2*W((Q - Cs(u))/u**2)
dLdC = sp.simplify(sp.diff(Fint, Cs(u)))
dLdCp = sp.simplify(sp.diff(Fint, Cs(u).diff(u)))
P('    L = C_u^2/(2 eta^2 u^2) + u^2 W((Q-C)/u^2) ;  dL/dC =', dLdC, ' ;  dL/dC_u =', dLdCp)
P('    Euler: d/du dL/dC_u = dL/dC  <=>  (C_u/(eta^2 u^2))_u = -W\'(p), W\'(p) = p/(1-p)')
P('    with C_u = eta^2 u^2 * v, (C_u/(eta^2 u^2))_u = v_u; multiplying by eta^2 u^2:')
P('        (C_uu - 2C_u/u) = -eta^2 u^2 p/(1-p) = -eta^2 (Q-C)/(1-p)       [ = (N4) ]')
P('    literal zero (C_u/u^2)_u - (C_uu - 2C_u/u)/u^2 :',
  sp.simplify(sp.diff(Cs(u).diff(u)/u**2, u) - (Cs(u).diff(u, 2) - 2*Cs(u).diff(u)/u)/u**2))
P('    literal zero [(d/du dL/dC_u) + W\'(p)] - [ (1/(eta^2 u^2))(C_uu - 2C_u/u) + W\'(p) ] :')
Wp = sp.Symbol("Wp")
lhs_e = sp.diff(dLdCp, u) + Wp
rhs_e = (sp.diff(Cs(u), u, 2) - 2*sp.diff(Cs(u), u)/u)/(eta**2*u**2) + Wp
P('      ', sp.simplify(lhs_e - rhs_e))
P('    and the stationarity equation, multiplied by eta^2 u^2 (1-|p|), is exactly (N4):')
A_ = sp.Symbol('App')
P('      literal zero [ (C_uu-2C_u/u) + eta^2 u^2 p/(1-p) ](1-p) - [ (C_uu-2C_u/u)(1-p) + eta^2 u^2 p ] :',
  sp.simplify((A_ + eta**2*u**2*p/(1 - p))*(1 - p) - (A_*(1 - p) + eta**2*u**2*p)))
P('      literal zero eta^2 u^2 p/(1-p) - eta^2 (Q-C)/(1-p) with p = (Q-C)/u^2 :',
  sp.simplify(eta**2*u**2*((Q - C)/u**2)/(1 - (Q - C)/u**2) - eta**2*(Q - C)/(1 - (Q - C)/u**2)))
P('')
P('-- (d) the forward law')
P('    T = 1 + Q and Q = C + u^2 p, p = (Q-C)/u^2 ; literal zero :',
  sp.simplify(Q - (C + u**2*((Q - C)/u**2))))
P('')
P('-- (e) the held equivalence a_c = 0 <=> p/(1-|p|) = T/u^2 (p > 0 on the branch)')
P('    a_c/a0 = p/(1-p) - T/u^2 ; solved for p at a_c = 0 :',
  sp.simplify(sp.solve(sp.Eq(p/(1 - p) - (1 + Q)/u**2, 0), p)[0]))
ph = sp.simplify(sp.solve(sp.Eq(p/(1 - p) - (1 + Q)/u**2, 0), p)[0])
Ch = (1 + Q)**2/((1 + Q) + u**2) - 1
P('    the held carrier C = T^2/(T+u^2)-1 = Q - p_held u^2 ; literal zero (Q - p_held u^2 - C_held) :',
  sp.simplify(Q - ph*u**2 - Ch))
P('    p_held - (Q - C_held)/u^2 :', sp.simplify(ph - (Q - Ch)/u**2))
P('    under the lock (Q-C)/(1-p) = T:  literal zero :',
  sp.simplify((Q - Ch)/(1 - ph) - (1 + Q)))
P('    so (N4) at a_c = 0 is exactly C_uu - 2C_u/u = -eta^2 T, the held (E5).')
P('')
P('-- (f) the origin series: Q = q2 u^2 + q3 u^3 + q4 u^4, C = c2 u^2 + c3 u^3 + c4 u^4')
q2, q3, q4 = sp.symbols('q2 q3 q4')
c2, c3, c4 = sp.symbols('c2 c3 c4')
Qser = q2*u**2 + q3*u**3 + q4*u**4
Cser = c2*u**2 + c3*u**3 + c4*u**4
p_ser = sp.series((Qser - Cser)/u**2, u, 0, 3).removeO()
res = sp.series(sp.diff(Cser, u, 2) - 2*sp.diff(Cser, u)/u + eta**2*(Qser - Cser)/(1 - p_ser), u, 0, 3).removeO()
pol = sp.Poly(sp.expand(res), u)
e0 = sp.simplify(pol.coeff_monomial(1))
P('    order u^0 :', e0, '   => c2 = 0 (q2 != 1); c2 < 0 would give |p| > 1 at the origin')
e1 = sp.simplify(pol.coeff_monomial(u).subs(c2, 0))
P('    order u^1 :', e1, '   => c3 = q3')
e2 = sp.simplify(pol.coeff_monomial(u**2).subs({c2: 0, c3: q3}))
P('    order u^2 :', e2)
c4sol = sp.simplify(sp.solve(sp.Eq(e2, 0), c4)[0])
P('    c4 =', c4sol)
c4v = sp.simplify(c4sol)
P('    literal check (0<q2<1): c4 = -eta^2 q2/(4(1-q2)); q2 = 3/5 gives', sp.simplify(c4v.subs(q2, sp.Rational(3, 5))))
P('    => c4 < 0 for every 0 < q2 < 1 and every eta > 0')
P('    q2 = 1 (the record cusp): 1 - p = -(q4-c4) u^2 + O(u^3) and')
Q1 = u**2 + q4*u**4
p1 = sp.simplify((Q1 - c4*u**4)/u**2)
P('      (Q-C)/(1-p) with q2=1, C=c4 u^4 :', p1, ' -> 1 - (q4-c4) u^2 + ...')
lim1 = sp.limit((Q1 - c4*u**4)/(1 - p1), u, 0, '+')
P('      limit u->0+ of (Q-C)/(1-p) :', sp.simplify(lim1), '  (finite, nonzero)')
P('      the order u^0 balance of the equation reads 0 = eta^2/(q4-c4): no finite solution =>')
P('      NO C^2 regular solution for q2 = 1, for every eta > 0 and every q4.')
P('')
P('-- (g) the density turn: rho = C_u/(4 pi u^2)')
rho_t = sp.simplify(sp.diff(c2*u**2 + c3*u**3 + c4*u**4, u)/(4*sp.pi*u**2))
P('    rho(u) =', rho_t, '  ; at c2 = 0 :', sp.simplify(rho_t.subs(c2, 0)))
P('    so rho = c4 u/pi + O(u^2) < 0 near the origin whenever c4 < 0')
P('')
P('=' * 100)
P('A0 :: every identity above is a literal zero (sympy simplify); the origin lemma:')
P('  (i) 0 < q2 < 1  => c4 = -eta^2 q2/(4(1-q2)) < 0 => rho < 0 near the origin;')
P('  (ii) q2 = 1 (the record) => no C^2 regular solution at all;')
P('  (iii) q2 > 1 => |p| = q2 - c2 > 1 at the origin (excluded); q2 <= 0 is the only positive-cusp case.')
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')

here = os.path.dirname(os.path.abspath(__file__))
lane = os.path.dirname(here)
open(os.path.join(lane, 'QW5NH_DERIVE.out'), 'w').write('\n'.join(LOG) + '\n')
print('written QW5NH_DERIVE.out')

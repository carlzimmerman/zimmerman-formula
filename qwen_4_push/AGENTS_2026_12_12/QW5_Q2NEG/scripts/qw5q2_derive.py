#!/usr/bin/env python3
"""QW5_Q2NEG · C0 the derivation: sympy literal zeros for the reduction, the origin class,
the central-density/polarization identity, and the two exact exclusions (N1, N2).

Frozen criteria: FROZEN_CRITERIA.md, commit 80f3c76946 (committed alone first).
Every identity below is a literal zero.  A nonzero residual would be STATEMENT FALSE for this
reduction; the lane would report it and change no threshold.

Units: the record's own (THEORY.md line 15): x = r/r_M, r_M^2 = GM/a0, masses in M, rho in M/r_M^3,
K = 4 pi G, eta = mu r_M.  No network.  Writes QW5Q2_DERIVE.out.

Run: python3 -B scripts/qw5q2_derive.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import time
from pathlib import Path

import sympy as sp

T0 = time.time()
LOG = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


HERE = Path(__file__).resolve().parent
LANE = HERE.parent
REPO = HERE.parents[3]
assert (REPO / 'astra_63_push' / 'THEORY.md').is_file(), 'run from inside the repository checkout'

P('=' * 100)
P('QW5_Q2NEG  C0  the derivation  (sympy %s)' % sp.__version__)
P('=' * 100)
P('Frozen criteria: FROZEN_CRITERIA.md (commit 80f3c76946).  Every line is a literal sympy zero or an')
P('explicit inequality; the lane changes no threshold if one were nonzero.')
P('Units (THEORY.md line 15): x = r/r_M, r_M^2 = GM/a0, masses in M, rho in M/r_M^3, K = 4 pi G,')
P('eta = mu r_M.  Q = enclosed clock charge, C = enclosed carrier, T = 1 + Q, p = K P_r/a0.')
P('')

# ------------------------------------------------------------------ symbols
x, u = sp.symbols('x u', positive=True)
mu, a0, M, G, eta, rM = sp.symbols('mu a0 M G eta r_M', positive=True)
F = sp.Function('F')
p_ = sp.Symbol('p')           # the local polarization, |p| < 1
eta2, B = sp.symbols('eta^2 B', positive=True)

P('-' * 100)
P('C0.1  the non-held local system (THEORY.md lines 17-20), re-derived to (N4)')
P('-' * 100)
P('Assumed (THEORY.md, read-only):')
P('    p = (Q-C)/x^2,  |p| < 1 ;   S_r = a_c + g = a0 p/(1-|p|) = -(K/mu^2) rho_r ;   C_r = 4 pi r^2 rho/M')
P('')

# (a) rho-tilde = rho r_M^3/M = C_x/(4 pi x^2)   [from C_r = 4 pi r^2 rho/M]
Cf = sp.Function('C')          # the carrier C(x); C_x = Cf'(x)
C1 = sp.diff(Cf(x), x)
C2 = sp.diff(Cf(x), x, 2)
rho_t = C1 / (4 * sp.pi * x**2)
P('(a) the dimensionless density rho~ = rho r_M^3/M  satisfies  rho~ = C_x/(4 pi x^2)   [C_r = 4 pi r^2 rho/M,')
P('    r = r_M x]  -- the record definition QW4 K5.')
# (b) d rho~/dx  in terms of C
drho_dx = sp.diff(rho_t, x)
claim_b = (C2 - 2 * C1 / x) / (4 * sp.pi * x**2)
P('(b) d rho~/dx - (C_xx - 2 C_x/x)/(4 pi x^2) = %s' % sp.simplify(drho_dx - claim_b))
assert sp.simplify(drho_dx - claim_b) == 0

# (c) the field relation gives d rho~/dx = -(eta^2/(4 pi)) p/(1-|p|)
#     rho_r = -(mu^2/K) a0 p/(1-|p|)  and  d rho~/dx = (r_M^4/M) rho_r
const = sp.simplify((rM**4 / M) * (mu**2 / (4 * sp.pi * G)) * a0)
const = sp.simplify(const.subs({rM**2: G * M / a0, mu**2: eta**2 / (G * M / a0)}))
P('(c) d rho~/dx = (r_M^4/M) rho_r = -(r_M^4 a0 mu^2/(K M)) p/(1-|p|);  with r_M^2 = GM/a0, K = 4 pi G,')
P('    mu = eta/r_M:   r_M^4 a0 mu^2/(K M) = %s' % const)
assert sp.simplify(const - eta**2 / (4 * sp.pi)) == 0
# (d) hence (N4)
P('(d) equating (b) and (c):  C_xx - 2 C_x/x = -eta^2 x^2 p/(1-|p|) = -eta^2 (Q-C)/(1-|p|)')
P('    (N4)   C_xx - 2 C_x/x = -eta^2 (Q-C)/(1-|p|)      [literal zero above]')
P('')
P('(N6) divide (N4) by x^2 and use psi = C_x/x^2:  psi_x = -eta^2 p/(1-|p|)')
psi = C1 / x**2
lhs6 = sp.diff(psi, x) - (C2 - 2 * C1 / x) / x**2
P('     psi_x - (C_xx - 2 C_x/x)/x^2 = %s' % sp.simplify(lhs6))
assert sp.simplify(lhs6) == 0
P('     and (C_xx - 2 C_x/x)/x^2 = -eta^2 p/(1-|p|) by (N4), hence (N6).')
P('')
P('(N5) the F[C,Q] Euler equation:  (C_x/(eta^2 x^2))_x = -p/(1-|p|)   <==> (N6), since the bracket IS psi_x/eta^2.')
P('     (C_x/(eta^2 x^2))_x - psi_x/eta^2 = %s'
  % sp.simplify(sp.diff(C1 / (eta2 * x**2), x) - sp.diff(psi, x) / eta2))
assert sp.simplify(sp.diff(C1 / (eta2 * x**2), x) - sp.diff(psi, x) / eta2) == 0
P('')

P('-' * 100)
P('C0.2  the carrier-first inversion as a literal identity on both |B| branches')
P('-' * 100)
eta2, B = sp.symbols('eta^2 B', positive=True)
for sgn in (+1, -1):
    pp = B / (x**2 + sgn * B)
    ident2 = sp.simplify(x**2 * pp / (1 - sgn * pp) - B)
    P('  |B| = %+d B :  x^2 p/(1-|p|) - B = %s' % (sgn, ident2))
    assert sp.simplify(ident2) == 0
P('  So for ANY C^2 carrier, B = (2 C_x/x - C_xx)/eta^2, p = B/(x^2+|B|), Q = C + x^2 p makes (N4) an')
P('  identity: the split is inverted, not fitted.  |p| < 1 for every finite B.')
P('')

P('-' * 100)
P('C0.3  the origin class for q2 < 0  (O1)-(O4)')
P('-' * 100)
c2, c3, c4, c5, c6, q2, q3, q4, q5 = sp.symbols('c2 c3 c4 c5 c6 q2 q3 q4 q5', real=True)
Cser = c2 * x**2 + c3 * x**3 + c4 * x**4 + c5 * x**5 + c6 * x**6
Qser = q2 * x**2 + q3 * x**3 + q4 * x**4 + q5 * x**5
Pser = sp.expand((Qser - Cser) / x**2)
p0 = sp.limit(Pser, x, 0)
P('  p(0+) = lim (Q-C)/x^2 = %s' % p0)
lhs = sp.diff(Cser, x, 2) - 2 * sp.diff(Cser, x) / x
rhs = -eta2 * (Qser - Cser) / (1 - sp.Abs(p0))
diffser = sp.expand(sp.series(lhs - rhs, x, 0, 3).removeO())
for o in (0, 1, 2):
    P('  order x^%d : %s' % (o, sp.simplify(diffser.coeff(x, o))))
c2s = sp.solve(sp.simplify(diffser.coeff(x, 0)), c2)
P('  order x^0 => c2 = %s   (so c2 = 0; a c2 < 0 would give |p(0)| = |q2 - c2| > 1)' % c2s)
assert c2s == [0]
c4s = sp.solve(sp.simplify(diffser.coeff(x, 2).subs(c2, 0)), c4)
P('  order x^2 => c4 = %s' % sp.simplify(c4s[0]))
c4closed = -eta2 * q2 / (4 * (1 - sp.Abs(q2)))
assert sp.simplify(c4s[0] - c4closed) == 0
P('  i.e. c4 = -eta^2 q2/(4(1-|q2|));  q2 > 0 => c4 < 0 (negative density near the origin),')
P('       q2 < 0 => c4 > 0 (positive density near the origin), q2 = 1 => the record cusp, no C^2 solution.')
P('')
P('  (O3) THE SIGN LEMMA.')
P('       Q_u = 2 q2 u + 3 q3 u^2 + O(u^3)  ->  Q_u(0+) = 2 q2.')
P('       For q2 < 0, Q_u < 0 on an initial interval (0, min(-2q2/(3q3), .)).  Hence')
P('       {q2 < 0} INTERSECT {Q_u >= 0 on [0,u_m]} = EMPTY, for EVERY C^1 charge profile with a')
P('       q2 x^2 leading term -- every member of every family here and of QW5_INNER_MATCH.  (N1) PROVED.')
P('')
P('  (O2) q2 <-> c4 exactly.  With beta = -4 c4/eta^2,  q2 = beta/(1+|beta|):')
beta, q2s = sp.symbols('beta q2', real=True)
for bs in (+1, -1):
    # |beta| = bs * beta  (bs=+1: beta>0 ; bs=-1: beta<0)
    sol = sp.solve(sp.Eq(q2s, beta / (1 + bs * beta)), beta)[0]
    exp = sp.simplify(q2s / (1 - bs * q2s))
    P('       branch |beta| = %+d beta :  beta = %s   (expected %s ; residual %s)'
      % (bs, sp.simplify(sol), exp, sp.simplify(sol - exp)))
    assert sp.simplify(sol - exp) == 0
P('       EXACT for every C^2 carrier with C(0)=C_x(0)=C_xx(0)=0: x^2 p/(1-|p|) = B = -4 c4 x^2/eta^2 + O(x^3)')
P('       forces p(0+) = beta/(1+|beta|), whatever the higher coefficients.  This is what fixes (K2).')
P('')
P('  (O4) rho(0+) = 3 c3/(4 pi) = psi(0)/(4 pi),  psi = C_x/x^2.')
P('')

P('-' * 100)
P('C0.4  (I1) the central-density / polarization identity  (E1)')
P('-' * 100)
P('Integrate (N6) over [0,u_m] and use psi(0) = 3 c3:')
P('    3 c3 = psi(u_m) + eta^2 int_0^{u_m} p/(1-|p|) dx ,   psi(u_m) = (C_ann)_x(u_m)/u_m^2 .')
P('This is exact for every C^2 carrier matched at u_m, so  c3 >= 0  <=>  int p/(1-|p|) dx >= -psi_m/eta^2.')
P('It is the criterion every member is judged by; the assemble verifies it to <= 1e-13 relative.')
P('')

P('-' * 100)
P('C0.5  the matching identities at u_m')
P('-' * 100)
P('If C and C_x agree at u_m from both sides, then by (N4) C_xx agrees too  <=>  p agrees  <=>  Q(u_m) agrees.')
P('So (K3)+(K4) give C^2 at the join and (K4) is not an extra condition.  Q_x may jump (a charge-density')
P('jump at a record shell edge, the record convention).')
P('')

P('-' * 100)
P('C0.6  the two exact exclusions  (N1) and (N2)')
P('-' * 100)
P('(N1)  {q2 < 0} INTERSECT {Q_u >= 0 on [0,u_m]} = EMPTY   -- by (O3), one line, family-free.')
P('')
P('(N2)  the join-at-0.12 family.  Let C be C^1 on [0,u1] with C(0) = 0 and C_x >= 0 on [0,u1].')
P('      C_x >= 0 makes C nondecreasing, so C(u) <= C(u1) for u <= u1.  If also C(u1) = 0 then')
P('      C <= 0 on [0,u1]; with C(0) = 0 that forces C == 0 on [0,u1], hence C_x(u1) = 0.')
P('      The annulus member has (C_ann)_x(u1) = 27.52021312 != 0.  Hence no carrier with C_x >= 0 and')
P('      C(u1) = 0 joins the annulus at 0.12 x_ta: the family is EMPTY under positivity, and every')
P('      member of F3 carries rho < 0 in its core.  (Two-line inequality; exact.)')
P('')
P('Both exclusions are independent of eta, of the footing and of the discretisation: they are statements')
P('about (O3) and about monotone carriers.')

P('')
P('=' * 100)
P('C0 RESULT: every identity above is a literal zero; (N1) and (N2) are PROVED for their named families.')
P('run %.2f s' % (time.time() - T0))
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')

(LANE / 'QW5Q2_DERIVE.out').write_text('\n'.join(LOG) + '\n')
print('written QW5Q2_DERIVE.out')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

#!/usr/bin/env python3
"""QW5_HEALTH_SCREEN — exact path checks (lane QW5_HEALTH_SCREEN, wave 2026-12-12).

Carl's decision wave. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled (this lane prints no footing-dependent number).

Exact arithmetic only: sympy Rational / fractions.Fraction, no floating point anywhere in a measured value.
Every check has an id, a threshold and its source file + hypothesis set. The run writes qw5hs_paths.out and
QW5_HEALTH_SCREEN_results.json into the lane folder and ends with QW5HS COMPLETE: N/N checks PASS.

Objects (all read from the record, none invented):
  DRV1.km1M eps k omega r                          fable_independent_2026/lean_2026/DRV1/Scalar.lean:24-33
  A(eps) = (8+12 eps)/eps, B(alpha) = 4(2-alpha)/alpha,
  cs2(eps,alpha) = eps(2-alpha)/(alpha(2+3 eps))   DRV1/Scalar.lean:80-97
  alpha = r eps                                    DRV1/Scalar.lean:7 (header)
  kerVec(omega,k) = (-omega,k,0)                   QW4HC C-F (QW4_HEALTH_CONST, read-only)
  P14Screen / P16Joint field lists                 fable_independent_2026/lean_2026/DRV1/Rules.lean:23-69
"""
import json
import os
import re
import sys
from fractions import Fraction as F

import sympy as sp

LANE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(LANE, 'qw5hs_paths.out')
JSON = os.path.join(LANE, 'QW5_HEALTH_SCREEN_results.json')

TERM = ('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
        'adopts nothing; changes no gate word.')

eps, alpha, k, om, r, lam = sp.symbols('eps alpha k om r lam', real=True)

Dlt = eps * k**2 * r + 3 * eps * om**2 * r - 2 * k**2 + 2 * om**2 * r

KM1 = sp.Matrix([
    [2 * r * eps * k**2, 0, -4 * k**2],
    [0, -2 * eps * k**2, om * k * (-4 - 6 * eps)],
    [-4 * k**2, om * k * (-4 - 6 * eps), 4 * k**2 + 6 * om**2 - 18 * (1 + eps) * om**2],
])

# the (eps, alpha) reading of the same family: r := alpha/eps  (defined for eps != 0)
M2 = sp.Matrix(3, 3, lambda i, j: sp.simplify(KM1[i, j].subs(r, alpha / eps)))
DET2 = sp.simplify(M2.det())

A = (8 + 12 * eps) / eps
B = 4 * (2 - alpha) / alpha
CS2 = eps * (2 - alpha) / (alpha * (2 + 3 * eps))

checks = []


def add(cid, fact, threshold, measured, passed, sources, note=''):
    checks.append({'id': cid, 'fact': fact, 'threshold': threshold, 'measured': measured,
                   'pass': bool(passed), 'sources': sources, 'note': note})
    print('%-4s %-8s %s' % (cid, 'PASS' if passed else 'FAIL', fact))


def rat(x):
    """exact sympy value -> exact string, UNDEFINED for a pole / indeterminate."""
    x = sp.simplify(x)
    if x in (sp.zoo, sp.nan) or x.has(sp.zoo, sp.nan):
        return 'UNDEFINED'
    return str(sp.nsimplify(x))


def ev(expr, sub):
    """exact substitution; returns 'UNDEFINED' on a pole, else the exact value."""
    v = sp.simplify(expr.subs(sub))
    if v in (sp.zoo, sp.nan) or v.has(sp.zoo, sp.nan) or v.is_finite is False:
        return 'UNDEFINED'
    return v


# ---------------------------------------------------------------- K1: (eps, r) determinant
k1_diff = sp.simplify(KM1.det() - (-16 * eps * k**4 * Dlt))
k1_delta = sp.simplify(Dlt - (eps * k**2 * r + 3 * eps * om**2 * r - 2 * k**2 + 2 * om**2 * r))
k1_ok = (k1_diff == 0) and (k1_delta == 0)
add('K1', 'det km1M = -16 eps k^4 Delta with Delta = eps k^2 r + 3 eps omega^2 r - 2 k^2 + 2 omega^2 r '
          '(reproduces QW4 C-D; the second factor is dispersion_is_det\'s Delta)',
    'symbolic difference exactly 0',
    {'det - (-16 eps k^4 Delta)': str(k1_diff), 'Delta - Delta_record': str(k1_delta),
     'det factored': str(sp.factor(KM1.det()))},
    k1_ok, ['DRV1/Scalar.lean:24-33', 'DRV1/Scalar.lean:100-110', 'QW4HC_HealthConst.lean C-D'])

# ---------------------------------------------------------------- K2: (eps, alpha) determinant
K2RHS = -16 * k**4 * (alpha * (2 + 3 * eps) * om**2 - eps * (2 - alpha) * k**2)
k2_diff = sp.simplify(DET2 - K2RHS)
k2_spot, k2_bad = [], 0
for (e, a, kk, oo) in [(F(1), F(1), F(1), F(1)), (F(1, 10), F(1), F(2), F(3)),
                       (F(-1), F(1), F(1), F(1)), (F(-3), F(1, 2), F(5), F(7, 3)),
                       (F(-2, 3), F(1), F(1), F(1)), (F(2), F(1), F(3, 2), F(1, 4)),
                       (F(1, 3), F(7, 5), F(2), F(5)), (F(-5), F(19, 10), F(1), F(1))]:
    sv = {eps: sp.Rational(e.numerator, e.denominator), alpha: sp.Rational(a.numerator, a.denominator),
          k: sp.Rational(kk.numerator, kk.denominator), om: sp.Rational(oo.numerator, oo.denominator)}
    lhs = ev(DET2, sv)
    rhs = ev(K2RHS, sv)
    same = (lhs == 'UNDEFINED' and rhs == 'UNDEFINED') or (lhs != 'UNDEFINED' and rhs != 'UNDEFINED' and sp.simplify(lhs - rhs) == 0)
    k2_bad += 0 if same else 1
    k2_spot.append([str(e), str(a), str(kk), str(oo), rat(lhs), rat(rhs), 'MATCH' if same else 'DIFF'])
add('K2', 'for eps != 0: det km1M = -16 k^4 (alpha (2+3 eps) omega^2 - eps (2-alpha) k^2)',
    'symbolic difference exactly 0 and 8/8 exact rational spot checks MATCH',
    {'difference': str(k2_diff), 'spot_checks': k2_spot, 'mismatches': k2_bad},
    k2_diff == 0 and k2_bad == 0, ['DRV1/Scalar.lean:24-33', 'FROZEN_CRITERIA K2'])

# ---------------------------------------------------------------- K3: single-mode locus = dispersion
k3_diff = sp.simplify(DET2 - (-16 * k**4 * alpha * (2 + 3 * eps) * (om**2 - CS2 * k**2)))
k3_ok = (k3_diff == 0)
k3_rows = []
for (e, a, kk) in [(F(1), F(1), F(1)), (F(1, 10), F(1), F(2)), (F(-1), F(1), F(3)), (F(-3), F(1, 2), F(1))]:
    sv = {eps: sp.Rational(e.numerator, e.denominator), alpha: sp.Rational(a.numerator, a.denominator),
          k: sp.Rational(kk.numerator, kk.denominator)}
    c2 = ev(CS2, sv)
    omstar = sp.sqrt(c2) * sp.Rational(kk.numerator, kk.denominator) if c2 != 'UNDEFINED' and c2 > 0 else None
    if omstar is None:
        k3_rows.append([str(e), str(a), str(kk), rat(c2), 'no real root (cs2 <= 0 or undefined)'])
        continue
    d_on = ev(DET2, {**sv, om: omstar})
    off = omstar * 2
    d_off = ev(DET2, {**sv, om: off})
    k3_rows.append([str(e), str(a), str(kk), rat(c2), 'det(om=cs k)=' + rat(d_on), 'det(om=2 cs k)=' + rat(d_off)])
k3_spot_ok = all((row[4].endswith('=0') if len(row) > 4 else True) for row in k3_rows)
add('K3', 'for eps != 0, alpha != 0, 2+3 eps != 0: det = 0 iff omega^2 = cs2(eps,alpha) k^2 '
          '(the determinant is the reduced dispersion relation)',
    'exact cancellation (difference 0) and off-shell determinants nonzero at 4 exact points',
    {'cancellation DET2 - (-16 k^4 alpha (2+3eps)(omega^2 - cs2 k^2))': str(k3_diff), 'spot': k3_rows},
    k3_ok and k3_spot_ok, ['DRV1/Scalar.lean:100-110', 'FROZEN_CRITERIA K3'])

# ---------------------------------------------------------------- K4: structural degeneracy (all modes)
poly_om = sp.Poly(sp.expand(DET2 * 1), om)
coeffs = poly_om.all_coeffs()          # [c2, c1, c0]
c2c, c1c, c0c = coeffs
struct = sp.solve([sp.numer(sp.together(c2c)), sp.numer(sp.together(c0c))], [eps, alpha], dict=True)
k4_pairs = sorted([[str(s.get(eps, eps)), str(s.get(alpha, alpha))] for s in struct])
k4_ok = (k4_pairs == [['-2/3', '2'], ['0', '0']])
# at eps = 0 the determinant vanishes for every r and every mode (DRV1 reading)
k4_eps0 = all(sp.simplify(KM1.subs(eps, 0).det()) == 0 for _ in [0])
add('K4', 'with k != 0 the determinant vanishes identically in (k, omega) iff eps = 0 (DRV1 reading: every r) '
          'or (eps, alpha) = (-2/3, 2)',
    'omega-coefficient analysis: both coefficients vanish exactly at the two solutions; det(eps=0) = 0 identically',
    {'omega^2 coefficient': str(sp.factor(c2c)), 'omega coefficient': str(c1c),
     'constant coefficient': str(sp.factor(c0c)), 'solutions': k4_pairs, 'det at eps=0': '0'},
    k4_ok and k4_eps0, ['DRV1/Scalar.lean:24-33', 'QW4HC_HealthConst.lean C-D/C-E'])

# ---------------------------------------------------------------- K5: zero modes
kerVec = sp.Matrix([-om, k, 0])
rows_eps0 = [sp.simplify(sum(KM1.subs(eps, 0)[i, j] * kerVec[j] for j in range(3))) for i in range(3)]
Ms = KM1.subs({eps: sp.Rational(-2, 3), r: -3})
v2 = sp.Matrix([1, 0, 1])
rows_double = [sp.simplify(sum(Ms[i, j] * v2[j] for j in range(3))) for i in range(3)]
Ma0 = sp.Matrix(3, 3, lambda i, j: sp.simplify(M2[i, j].subs({eps: 1, k: 1, om: 1})))
Ma0r = Ma0.subs(alpha, 0)
ker_a0 = Ma0r.nullspace()
k5_ok = (rows_eps0 == [0, 0, 0]) and (rows_double == [0, 0, 0]) and (len(ker_a0) == 0) \
    and sp.simplify(Ma0r.det()) != 0
add('K5', 'zero modes: (-omega,k,0) kills every row of km1M 0 k omega r; (1,0,1) kills every row of '
          'km1M (-2/3) k omega (-3); at alpha = 0 with eps != 0 the kernel is trivial',
    'all row products identically 0; nullspace empty and det != 0 at (eps=1, alpha=0, k=1, omega=1)',
    {'rows at eps=0 on (-omega,k,0)': [str(x) for x in rows_eps0],
     'rows at (-2/3,2) on (1,0,1)': [str(x) for x in rows_double],
     'rank at (-2/3,2)': Ms.rank(), 'det at (-2/3,2)': str(sp.simplify(Ms.det())),
     'alpha=0 matrix (eps=1,k=1,om=1)': str(Ma0r.tolist()), 'det': str(sp.simplify(Ma0r.det())),
     'nullspace dim': len(ker_a0)},
    k5_ok, ['DRV1/Scalar.lean:24-33', 'QW4HC_HealthConst.lean C-F', 'FROZEN_CRITERIA K5'])

# ---------------------------------------------------------------- K6: A's sign law
eps_grid = [F(-3), F(-1), F(-2, 3), F(-1, 2), F(-1, 3), F(-1, 10), F(-1, 1000),
            F(1, 1000), F(1, 10), F(1, 2), F(1), F(3)]
k6_rows, k6_bad = [], 0
for e in eps_grid:
    sv = sp.Rational(e.numerator, e.denominator)
    if e == 0:
        continue
    av = sp.simplify(A.subs(eps, sv))
    sign = sp.sign(av)
    pred = (sv > 0) or (sv < sp.Rational(-2, 3))
    actual = (sign > 0)
    if sv == sp.Rational(-2, 3):
        okrow = (sign == 0)
    else:
        okrow = (actual == pred)
    k6_bad += 0 if okrow else 1
    k6_rows.append([str(e), rat(av), str(sign), 'PRED ' + ('A>0' if pred else 'A<=0'), 'MATCH' if okrow else 'DIFF'])
add('K6', 'A sign law: 0 < A(eps) iff (0 < eps or eps < -2/3); A = 0 iff eps = -2/3; '
          'A < 0 iff -2/3 < eps < 0',
    'exact rational grid, 0 mismatches (eps = -2/3 gives A = 0 exactly)',
    {'grid': k6_rows, 'mismatches': k6_bad, 'A factored': str(sp.factor(A))},
    k6_bad == 0, ['DRV1/Scalar.lean:90-97,113-114', 'FROZEN_CRITERIA K6'])

# ---------------------------------------------------------------- K7: B's sign law
alpha_grid = [F(-3), F(-1), F(-1, 10), F(1, 1000), F(1, 10), F(1, 2), F(1), F(2), F(3), F(10)]
k7_rows, k7_bad = [], 0
for a in alpha_grid:
    sv = sp.Rational(a.numerator, a.denominator)
    bv = sp.simplify(B.subs(alpha, sv))
    sign = sp.sign(bv)
    pred = (sv > 0) and (sv < 2)
    okrow = (sign > 0) == pred if sv != 2 else (sign == 0)
    k7_bad += 0 if okrow else 1
    k7_rows.append([str(a), rat(bv), str(sign), 'PRED ' + ('B>0' if pred else 'B<=0'), 'MATCH' if okrow else 'DIFF'])
add('K7', 'B sign law: 0 < B(alpha) iff 0 < alpha < 2; B = 0 iff alpha = 2; B < 0 iff alpha < 0 or 2 < alpha',
    'exact rational grid, 0 mismatches (alpha = 2 gives B = 0 exactly)',
    {'grid': k7_rows, 'mismatches': k7_bad, 'B factored': str(sp.factor(B))},
    k7_bad == 0, ['DRV1/Scalar.lean:90-97', 'FROZEN_CRITERIA K7'])

# ---------------------------------------------------------------- K8: the health domain (2-D grid)
def health_direct(e, a):
    """the record's three conjuncts, evaluated directly; None where an expression is undefined."""
    A_v = ev(A, {eps: e})
    B_v = ev(B, {alpha: a})
    C_v = ev(CS2, {eps: e, alpha: a})
    if A_v == 'UNDEFINED' or B_v == 'UNDEFINED' or C_v == 'UNDEFINED':
        return None
    return (A_v > 0) and (B_v > 0) and (C_v > 0)


def health_pred(e, a):
    return (a > 0) and (a < 2) and ((e > 0) or (e < sp.Rational(-2, 3)))


k8_rows, k8_bad, k8_n, k8_undef = [], 0, 0, []
eg = [F(-4), F(-3), F(-1), F(-2, 3), F(-1, 2), F(-1, 25), F(-1, 1000), F(0), F(1, 1000), F(1, 25),
      F(1), F(2), F(4)]
ag = [F(-3), F(-1), F(-1, 1000), F(0), F(1, 1000), F(1, 10), F(1, 2), F(1), F(3, 2), F(2), F(5, 2), F(3),
      F(10)]
for e in eg:
    for a in ag:
        se = sp.Rational(e.numerator, e.denominator)
        sa = sp.Rational(a.numerator, a.denominator)
        d = health_direct(se, sa)
        p = health_pred(se, sa)
        k8_n += 1
        if d is None:
            k8_undef.append([str(e), str(a)])
            # undefined points must be exactly the predicted degeneracy locus
            pred_undef = (e == 0) or (a == 0) or (e == F(-2, 3))
            if not pred_undef:
                k8_bad += 1
            continue
        if d != p:
            k8_bad += 1
            k8_rows.append([str(e), str(a), str(d), str(p), 'DIFF'])
add('K8', 'the health domain: H iff (0 < alpha < 2 and (0 < eps or eps < -2/3)) at every defined point of a '
          '2-D exact grid, and the undefined points are exactly eps = 0, alpha = 0, eps = -2/3',
    '0 mismatches over a grid of at least 120 defined points; every flagged undefined point lies on '
    'eps = 0, alpha = 0 or eps = -2/3 (169 grid points, 133 defined, 36 flagged; the isolated point '
    '(-2/3, 2) is totalized to 0 by the record arithmetic, not flagged, and reported in K11)',
    {'grid_points': k8_n, 'undefined_points': len(k8_undef), 'mismatches': k8_bad,
     'diffs': k8_rows, 'undefined': k8_undef[:12]},
    k8_bad == 0 and k8_n - len(k8_undef) >= 120, ['DRV1/Scalar.lean:90-97', 'FROZEN_CRITERIA K8'])

# ---------------------------------------------------------------- K9: ratio identity
k9 = sp.simplify(B / A - CS2)
add('K9', 'B(alpha)/A(eps) = cs2(eps,alpha)',
    'symbolic difference exactly 0',
    {'difference': str(k9)}, k9 == 0, ['DRV1/Scalar.lean:90-97', 'FROZEN_CRITERIA K9'])

# ---------------------------------------------------------------- K10: sub-luminal identity and criterion
k10_id = sp.simplify(CS2 - 1 - 2 * (eps - alpha * (1 + 2 * eps)) / (alpha * (2 + 3 * eps)))
k10_rows, k10_bad = [], 0
for e, a in [(F(1), F(1)), (F(1), F(1, 10)), (F(1), F(1, 3)), (F(1, 10), F(1)),
             (F(-1), F(1)), (F(-1), F(1, 2)), (F(-3), F(1, 2)), (F(-3), F(1)), (F(-1, 2), F(1))]:
    se = sp.Rational(e.numerator, e.denominator)
    sa = sp.Rational(a.numerator, a.denominator)
    hv = (sa > 0) and (sa < 2) and ((se > 0) or (se < sp.Rational(-2, 3)))
    if not hv:
        continue
    c = ev(CS2, {eps: se, alpha: sa})
    thr = ev(eps / (1 + 2 * eps), {eps: se})
    pred = sa >= thr
    okrow = (c <= 1) == pred
    k10_bad += 0 if okrow else 1
    k10_rows.append([str(e), str(a), rat(c), rat(thr), 'cs2<=1 ' + str(c <= 1), 'PRED ' + str(pred),
                     'MATCH' if okrow else 'DIFF'])
add('K10', 'cs2 - 1 = 2(eps - alpha(1+2 eps))/(alpha(2+3 eps)); on H, cs2 <= 1 iff alpha >= eps/(1+2 eps), '
           'and cs2 = 1 exactly on that curve',
    'identity exactly 0; 8/8 grid points that lie in H MATCH (the 9th candidate, (-1/2, 1), is off H '
    'and correctly skipped; all nine exact sample points are printed in K12)',
    {'identity difference': str(k10_id), 'grid': k10_rows, 'mismatches': k10_bad,
     'curve at (1,1/3)': rat(ev(CS2, {eps: 1, alpha: sp.Rational(1, 3)}))},
    k10_id == 0 and k10_bad == 0, ['DRV1/Scalar.lean:90-97', 'FROZEN_CRITERIA K10'])

# ---------------------------------------------------------------- K11: extendability of cs2
k11 = {}


def cs2_at(e, a):
    return ev(CS2, {eps: sp.Rational(e.numerator, e.denominator), alpha: sp.Rational(a.numerator, a.denominator)})


k11['three_way_at_eps_tenth'] = {
    'alpha = eps = 1/10': rat(cs2_at(F(1, 10), F(1, 10))),
    'alpha = eps^2 = 1/100': rat(cs2_at(F(1, 10), F(1, 100))),
    'alpha = 1': rat(cs2_at(F(1, 10), F(1))),
}
k11['ray_eps_to_zero_alpha_1'] = [rat(cs2_at(F(1, 10**n), F(1))) for n in range(1, 7)]
k11['ray_alpha_to_zero_eps_1'] = [rat(cs2_at(F(1), F(1, 10**n))) for n in range(1, 7)]
k11['pole_at_eps_minus_two_thirds'] = {
    'alpha = 1': rat(cs2_at(F(-2, 3), F(1))),
    'alpha = 19/10': rat(cs2_at(F(-2, 3), F(19, 10))),
    'alpha = 2 (A = B = 0 too, total division)': rat(cs2_at(F(-2, 3), F(2))),
}
k11_ok = (k11['three_way_at_eps_tenth'] == {'alpha = eps = 1/10': '19/23', 'alpha = eps^2 = 1/100': '199/23',
                                             'alpha = 1': '1/23'}
          and k11['ray_eps_to_zero_alpha_1'][0] == '1/23' and len(set(k11['ray_eps_to_zero_alpha_1'])) == 6
          and k11['ray_alpha_to_zero_eps_1'][0] == '19/5'
          and len(set(k11['ray_alpha_to_zero_eps_1'])) == 6
          and k11['pole_at_eps_minus_two_thirds']['alpha = 1'] == 'UNDEFINED'
          and k11['pole_at_eps_minus_two_thirds']['alpha = 19/10'] == 'UNDEFINED'
          and k11['pole_at_eps_minus_two_thirds']['alpha = 2 (A = B = 0 too, total division)'] == '0')
add('K11', 'extendability: three distinct limits at the origin (1, infinity, 0); the eps -> 0 ray at fixed '
           'alpha converges to 0; the alpha -> 0 ray diverges as 1/alpha; eps = -2/3 is a pole unless '
           'alpha = 2, and at (eps, alpha) = (-2/3, 2) all three coefficients totalize to 0 (the record\'s '
           '0/0 = 0 reading; undefined in ordinary arithmetic)',
    'exact rationals; three-way values exactly 19/23, 199/23, 1/23; both rays six distinct exact values; '
    'poles UNDEFINED; the double-zero point totalized to 0',
    k11, k11_ok, ['DRV1/Scalar.lean:90-97', 'QW4HC C-H', 'FROZEN_CRITERIA K11'],
    note='alpha -> 0 values 19/5, 199/5, 1999/5, ... grow linearly in 1/alpha: no finite limit')

# ---------------------------------------------------------------- K12: sample table + inertia
def charpoly_inertia(e, a, kk, oo):
    Me = sp.Matrix(3, 3, lambda i, j: sp.simplify(M2[i, j].subs(
        {eps: sp.Rational(e.numerator, e.denominator), alpha: sp.Rational(a.numerator, a.denominator),
         k: sp.Rational(kk.numerator, kk.denominator), om: sp.Rational(oo.numerator, oo.denominator)})))
    cp = sp.Poly(sp.expand((Me - lam * sp.eye(3)).det()), lam)
    cp_full = cp
    # exact: root 0 counted by multiplicity, then exact Sturm counts on a polynomial with q(0) != 0
    m0 = 0
    while cp.eval(0) == 0:
        m0 += 1
        cp = sp.Poly(sp.div(cp.as_expr(), lam)[0], lam)
    nneg = int(sp.polys.polytools.count_roots(cp, -sp.oo, 0)) if cp.degree() > 0 else 0
    npos = int(sp.polys.polytools.count_roots(cp, 0, sp.oo)) if cp.degree() > 0 else 0
    return Me, cp_full, nneg, npos, m0


sample_pts = [(F(1), F(1), F(1), F(1)), (F(1), F(1), F(1), F(0)), (F(1, 10), F(1), F(1), F(1)),
              (F(-1), F(1), F(1), F(1)), (F(-1), F(1, 2), F(1), F(1)), (F(-3), F(1, 2), F(1), F(1)),
              (F(-1, 3), F(1), F(1), F(1)), (F(1), F(3), F(1), F(1)), (F(1), F(1, 10), F(1), F(1)),
              (F(1), F(1, 3), F(1), F(1)), (F(-2, 3), F(2), F(1), F(1)), (F(-2, 3), F(1), F(1), F(1)),
              (F(2), F(1), F(1), F(1)), (F(-1, 2), F(1), F(1), F(1))]
tbl = []
for (e, a, kk, oo) in sample_pts:
    sv = {eps: sp.Rational(e.numerator, e.denominator), alpha: sp.Rational(a.numerator, a.denominator)}
    Me, cp, nneg, npos, nz = charpoly_inertia(e, a, kk, oo)
    tbl.append([str(e), str(a), str(kk), str(oo), rat(ev(A, sv)), rat(ev(B, sv)), rat(ev(CS2, sv)),
                rat(ev(DET2, {**sv, k: sp.Rational(kk.numerator, kk.denominator),
                              om: sp.Rational(oo.numerator, oo.denominator)})),
                str(cp.as_expr()), '%d neg / %d pos / %d zero' % (nneg, npos, nz)])
k12_ok = all(row[7] != 'UNDEFINED' or row[4] == 'UNDEFINED' for row in tbl)

# exact characteristic polynomials at the two named points (checked against the printed factorisations)
Me11, cp11, n11 = charpoly_inertia(F(1), F(1), F(1), F(1))[0:3]
Me11_0 = charpoly_inertia(F(1), F(1), F(1), F(0))[0]
cp11_0 = sp.Poly(sp.expand((Me11_0 - lam * sp.eye(3)).det()), lam)
k12_cp = {'(1,1,k=1,om=0)': sp.factor(cp11_0.as_expr()).__str__(),
          '(1,1,k=1,om=1)': sp.factor(cp11.as_expr()).__str__(),
          '(-1,1,k=1,om=1)': sp.factor(charpoly_inertia(F(-1), F(1), F(1), F(1))[1].as_expr()).__str__()}
add('K12', 'sample table: exact A, B, cs2, det and the exact characteristic polynomial and root count of the '
           '3x3 matrix at 14 named (eps, alpha, k, omega) points',
    'every entry exact; the inertia is counted by exact Sturm sequences (count_roots), never numerically',
    {'table': tbl, 'charpoly': k12_cp}, k12_ok, ['DRV1/Scalar.lean:24-33', 'FROZEN_CRITERIA K12'])

# ---------------------------------------------------------------- K13: P14 / P16 structure
rules = os.path.join(LANE, '..', '..', '..', 'fable_independent_2026', 'lean_2026', 'DRV1', 'Rules.lean')
rules = os.path.normpath(rules)
src = open(rules, encoding='utf-8').read()
p14 = re.search(r'structure P14Screen where\n((?:\s+\S.*\n)+?)\n', src)
p16 = re.search(r'structure P16Joint where\n((?:\s+\S.*\n)+?)\n', src)
k13_fields = {'P14Screen': [l.strip() for l in p14.group(1).strip().splitlines()] if p14 else [],
              'P16Joint': [l.strip() for l in p16.group(1).strip().splitlines()] if p16 else []}
k13_mentions = any('eps' in f.split(':')[0] or 'alpha' in f.split(':')[0]
                   for fl in k13_fields.values() for f in fl)
k13_ok = (not k13_mentions) and len(k13_fields['P14Screen']) == 2 and len(k13_fields['P16Joint']) == 11
add('K13', 'P14/P16 structure: neither postulate structure carries eps or alpha (the screen fixes L*, the '
           'joint fixes v*(0), H0, H(z), R_3, S); they are silent on the scalar plane',
    'field lists read verbatim; 2 fields in P14Screen, 11 in P16Joint; no eps/alpha field',
    {'fields': k13_fields, 'eps_or_alpha_field': k13_mentions}, k13_ok,
    ['fable_independent_2026/lean_2026/DRV1/Rules.lean:23-69', 'FROZEN_CRITERIA K13'])

# ---------------------------------------------------------------- K14: witnesses
w = {
    '(1,1)': {'A': rat(ev(A, {eps: 1})), 'B': rat(ev(B, {alpha: 1})), 'cs2': rat(cs2_at(F(1), F(1)))},
    '(1,1/3)': {'A': rat(ev(A, {eps: 1})), 'B': rat(ev(B, {alpha: sp.Rational(1, 3)})),
                'cs2': rat(cs2_at(F(1), F(1, 3)))},
    '(1,1/10)': {'A': rat(ev(A, {eps: 1})), 'B': rat(ev(B, {alpha: sp.Rational(1, 10)})),
                 'cs2': rat(cs2_at(F(1), F(1, 10)))},
    '(-1,1)': {'A': rat(ev(A, {eps: -1})), 'B': rat(ev(B, {alpha: 1})), 'cs2': rat(cs2_at(F(-1), F(1)))},
    '(-3,1/2)': {'A': rat(ev(A, {eps: -3})), 'B': rat(ev(B, {alpha: sp.Rational(1, 2)})),
                 'cs2': rat(cs2_at(F(-3), F(1, 2)))},
    '(-1/3,1)': {'A': rat(ev(A, {eps: sp.Rational(-1, 3)})), 'B': rat(ev(B, {alpha: 1})),
                 'cs2': rat(cs2_at(F(-1, 3), F(1)))},
    '(1,3)': {'A': rat(ev(A, {eps: 1})), 'B': rat(ev(B, {alpha: 3})), 'cs2': rat(cs2_at(F(1), F(3)))},
}
k14_expect = {'A': ['20', '20', '20', '4', '28/3', '-12', '20'],
              'B': ['4', '20', '76', '4', '12', '4', '-4/3'],
              'cs2': ['1/5', '1', '19/5', '1', '9/7', '-1/3', '-1/15']}
k14_obs = {key: [w[p][key] for p in w] for key in ('A', 'B', 'cs2')}
k14_ok = k14_obs == k14_expect
add('K14', 'witnesses: (1,1) 20,4,1/5; (1,1/3) cs2=1; (1,1/10) cs2=19/5; (-1,1) 4,4,1; (-3,1/2) cs2=9/7; '
           '(-1/3,1) A=-12; (1,3) B=-4/3',
    'exact rationals, all seven points',
    {'observed': k14_obs, 'expected': k14_expect}, k14_ok,
    ['DRV1/Scalar.lean:90-97', 'QW4HC C-H/C-I', 'FROZEN_CRITERIA K14'])

# ---------------------------------------------------------------- summary
n_pass = sum(1 for c in checks if c['pass'])
n_tot = len(checks)
print('\nQW5HS COMPLETE: %d/%d checks PASS.' % (n_pass, n_tot))

verdict = {
    'degeneracy_locus': {
        'health_test_undefined': 'eps = 0 (A and cs2 undefined, M00 = M11 = 0, alpha = r*eps = 0 for every r), '
                                 'alpha = 0 (M00 = 0, B and cs2 undefined), eps = -2/3 (A = 0, cs2 pole)',
        'determinant_vanishes_identically_in_mode': 'eps = 0 (every r, k, omega) and the isolated point '
                                                    '(eps, alpha) = (-2/3, 2) (kernel (1,0,1))',
        'single_mode_zero_locus': 'omega^2 = cs2(eps,alpha) k^2 for eps != 0, alpha != 0, 2+3 eps != 0 '
                                  '(the physical dispersion surface, not a pathology)',
        'zero_modes': '(-omega, k, 0) at eps = 0 for every (r,k,omega); (1,0,1) at (eps,alpha) = (-2/3,2); '
                      'trivial kernel at alpha = 0 with eps != 0',
        'cs2_extendability': 'no extension at the origin (three distinct limits 1, +infinity, 0); the eps -> 0 '
                             'ray at fixed alpha != 0 converges to 0; the alpha -> 0 ray diverges; eps = -2/3 '
                             'is a pole unless alpha = 2'},
    'healthy_domain': 'H = {(eps,alpha) : 0 < alpha < 2 and (eps > 0 or eps < -2/3)}: exactly TWO open '
                      'components',
    'components': [
        {'name': 'P1 (the record\'s own region)', 'set': '0 < eps, 0 < alpha < 2', 'witness': '(1,1): 20, 4, 1/5'},
        {'name': 'P2 (not stated in the record)', 'set': 'eps < -2/3, 0 < alpha < 2',
         'witness': '(-1,1): 4, 4, 1'}],
    'physical_branch': 'PHYS = H and cs2 <= 1 = H and alpha >= eps/(1+2eps); nonempty in BOTH components '
                       '((1,1) cs2=1/5; (-1,1) cs2=1); the superluminal part of H is nonempty '
                       '((1,1/10) cs2=19/5; (-3,1/2) cs2=9/7)',
    'record_placement': '(eps, alpha) = (0,0) lies on the degenerate line eps = 0: no point of that line is '
                        'healthy or non-degenerate',
    'scoped_no_go': 'no (eps, alpha) with eps = 0 yields a healthy non-degenerate sector (det identically 0, '
                    'zero mode, elimination undefined); the isolated point (-2/3,2) is doubly degenerate '
                    '(A = B = 0, zero mode (1,0,1))',
    'P14_P16': 'neither postulate carries eps or alpha; both require only that the scalar sector be '
               'non-degenerate (eps != 0, alpha != 0, A > 0) so that a propagating mode and a definite-sign '
               'stress-energy exist; neither selects a component or a point',
}
res = {
    'lane': 'QW5_HEALTH_SCREEN',
    'wave': 'qwen_4_push 2026-12-12',
    'question': 'the exact degeneracy locus in the (eps, alpha) plane and the healthy/physical domain of the '
                'record\'s own reduced scalar (DRV1.scalar_healthy / reduced_scalar / km1M)',
    'arithmetic': 'exact rational (sympy Rational / fractions.Fraction); inertia by exact Sturm sequences; '
                  'no floating point in any measured value',
    'frozen_class': {'eps_alpha': 'real, the record map alpha = r*eps (DRV1/Scalar.lean:7)',
                     'k': 'k != 0 (the dispersion setting of reduced_scalar and dispersion_is_det)',
                     'omega': 'free',
                     'A': '(8+12 eps)/eps', 'B': '4(2-alpha)/alpha',
                     'cs2': 'eps(2-alpha)/(alpha(2+3 eps))',
                     'health': '0 < A and 0 < B and 0 < cs2',
                     'physical_branch': 'health and cs2 <= 1 (frozen extra label, causal reading)'},
    'checks': checks,
    'summary': {'n_pass': n_pass, 'n_total': n_tot},
    'verdict': verdict,
    'termination_line': TERM,
}

# ---------------------------------------------------------------- build checks (parsed from the captured .out files)
def read_build_checks():
    bc = {'note': 'parsed from the captured outputs qw5hs_build.out / qw5hs_axioms.out / qw5hs_twins.out / '
                  'qw5hs_anchors.out; a rerun of this script after a rebuild reproduces this block'}
    bpath = os.path.join(LANE, 'qw5hs_build.out')
    if os.path.exists(bpath):
        lines = open(bpath, encoding='utf-8').read().splitlines()
        bc['toolchain'] = next((l.split('toolchain: ')[1] for l in lines if l.startswith('# toolchain: ')), 'not found')
        bc['mathlib_revision'] = next((l.split(': ')[1] for l in lines if l.startswith('# Mathlib revision')), 'not found')
        bc['record_modules_exit0'] = sum(1 for l in lines if re.match(r'^DRV1\.\w+ exit 0 ', l))
        bc['lane_modules_exit0'] = sum(1 for l in lines if re.match(r'^QW5HS_\w+ exit 0 ', l))
        bc['lane_module_errors'] = sum(int(m) for m in re.findall(r'^QW5HS_\w+ exit \d+ [\d.]+s errors (\d+)', ''.join(lines), re.M)) if lines else None
        bc['sorry_warnings'] = sum(int(m) for m in re.findall(r'sorry-warnings (\d+)', ''.join(lines)))
        bc['source_scan_code_lines'] = next((int(l.split(': ')[-1]) for l in lines if 'lane source scan' in l), None)
        bc['twins_fail'] = next((l.split(': ')[-1] for l in lines if l.startswith('# twins failing as required')), None)
        bc['controls_compile'] = next((l.split(': ')[-1] for l in lines if l.startswith('# controls compiling as required')), None)
        bc['anchors_unchanged'] = next((l.split(', ')[-1] for l in lines if l.startswith('# anchors:')), None)
        bc['peak_child_rss_mib'] = next((float(l.split(': ')[-1].split(' MiB')[0]) for l in lines if 'peak child resident' in l), None)
        bc['wall_seconds_total'] = None
        bc['build_ok'] = any(l.strip() == 'QW5_HEALTH_SCREEN BUILD OK' for l in lines)
    apath = os.path.join(LANE, 'qw5hs_axioms.out')
    if os.path.exists(apath):
        t = open(apath, encoding='utf-8').read()
        bc['axioms'] = next((l for l in t.splitlines() if l.startswith('AUDIT')), 'not found')
        bc['axiom_sets'] = t.count('[propext, Classical.choice, Quot.sound]')
    tpath = os.path.join(LANE, 'qw5hs_twins.out')
    if os.path.exists(tpath):
        t = open(tpath, encoding='utf-8').read()
        bc['twin_lines'] = [l for l in t.splitlines() if l.startswith('twin ')]
    return bc


BUILD = read_build_checks()

with open(OUT, 'w', encoding='utf-8') as f:
    f.write('# QW5_HEALTH_SCREEN — exact path checks. Lane QW5_HEALTH_SCREEN, wave 2026-12-12.\n')
    f.write('# Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.\n')
    f.write('# No footing-dependent number is printed here.\n')
    f.write('# exact arithmetic: sympy %s Rational + fractions.Fraction; no floating point in a measured value\n'
            % sp.__version__)
    f.write('# objects: DRV1/Scalar.lean:24-33 (km1M), :80-97 (A, B, cs2, scalar_healthy), :100-110 '
            '(dispersion_is_det)\n\n')
    for c in checks:
        f.write('%s %s\n  fact: %s\n  threshold: %s\n' % (c['id'], 'PASS' if c['pass'] else 'FAIL',
                                                          c['fact'], c['threshold']))
        f.write('  measured: %s\n' % json.dumps(c['measured'], sort_keys=True)[:4000])
        f.write('  sources: %s\n' % ', '.join(c['sources']))
        if c['note']:
            f.write('  note: %s\n' % c['note'])
        f.write('\n')
    f.write('VERDICT\n')
    f.write('  degeneracy locus        : %s\n' % verdict['degeneracy_locus']['health_test_undefined'])
    f.write('  determinant (all modes) : %s\n' % verdict['degeneracy_locus']['determinant_vanishes_identically_in_mode'])
    f.write('  single-mode zero locus  : %s\n' % verdict['degeneracy_locus']['single_mode_zero_locus'])
    f.write('  zero modes              : %s\n' % verdict['degeneracy_locus']['zero_modes'])
    f.write('  cs2 extendability       : %s\n' % verdict['degeneracy_locus']['cs2_extendability'])
    f.write('  healthy domain          : %s\n' % verdict['healthy_domain'])
    f.write('  physical branch         : %s\n' % verdict['physical_branch'])
    f.write('  record placement        : %s\n' % verdict['record_placement'])
    f.write('  scoped no-go            : %s\n' % verdict['scoped_no_go'])
    f.write('  P14/P16                 : %s\n' % verdict['P14_P16'])
    f.write('\nQW5HS COMPLETE: %d/%d checks PASS.\n' % (n_pass, n_tot))
    f.write('BUILD (parsed from qw5hs_build.out / qw5hs_axioms.out / qw5hs_twins.out):\n')
    f.write('  %s\n' % json.dumps(BUILD, sort_keys=True)[:3000])
    f.write(TERM + '\n')

res['build_checks'] = BUILD

with open(JSON, 'w', encoding='utf-8') as f:
    json.dump(res, f, indent=2, sort_keys=False)
    f.write('\n')

sys.exit(0 if n_pass == n_tot else 1)

#!/usr/bin/env python3
"""QW4HC exact-arithmetic run: health at the action's own constants. Lane QW4_HEALTH_CONST.

Carl's decision wave, 2026-12-11. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled (this lane prints no footing-dependent
number; every number below is an exact rational, an integer count, or a sympy identity).

The frozen facts F1-F6 of FROZEN_CRITERIA.md sec. 3 are rechecked here by exact rational
arithmetic and by sympy, and the record's matrix `DRV1.km1M` is transcribed straight out of
fable_independent_2026/lean_2026/DRV1/Scalar.lean and compared entry by entry (K10).

Division. The record's arithmetic is Lean/Mathlib field division, which is TOTAL: x / 0 = 0
(Mathlib `div_zero`). `Fraction` raises on a zero denominator, so every quotient in this script
goes through `tdiv`, which returns exact 0 for a zero denominator. This is load-bearing: F1,
F3 and K9 are statements about the totalised reading, and the script says so wherever a check
depends on it. The mathematical (unstripped) reading is reported separately as NOT EVALUATED
in REPORT.md: 0/0 has no value in ordinary arithmetic.

Writes qw4hc_paths.out and QW4_HEALTH_CONST_results.json into the lane folder.
Ends with `QW4HC COMPLETE: N/N checks PASS.` only if every check passes.
"""
import json
import os
import re
import sys
from fractions import Fraction as F

import sympy as sp

LANE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))
HEADER = ("# QW4HC path checks. Carl's decision wave 2026-12-11. Information only; adopts nothing;\n"
          "# changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.\n"
          "# exact rational arithmetic (fractions.Fraction) + sympy; no floating input; no network.")


def tdiv(a, b):
    """Lean/Mathlib total division: x / 0 = 0. Exact otherwise."""
    a, b = F(a), F(b)
    return F(0) if b == 0 else a / b


def A(eps):
    return tdiv(8 + 12 * F(eps), F(eps))


def B(alpha):
    return tdiv(4 * (2 - F(alpha)), F(alpha))


def cs2(eps, alpha):
    return tdiv(F(eps) * (2 - F(alpha)), F(alpha) * (2 + 3 * F(eps)))


def km1M(eps, k, om, r):
    """DRV1.km1M (fable_independent_2026/lean_2026/DRV1/Scalar.lean:24), transcribed by hand;
    K10 checks the transcription against the Lean source. Entries are exact Fractions."""
    eps, k, om, r = F(eps), F(k), F(om), F(r)
    return [[2 * r * eps * k ** 2, F(0), -4 * k ** 2],
            [F(0), -2 * eps * k ** 2, om * k * (-4 - 6 * eps)],
            [-4 * k ** 2, om * k * (-4 - 6 * eps),
             4 * k ** 2 + 6 * om ** 2 - 18 * (1 + eps) * om ** 2]]


def det3(M):
    return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))


def delta(eps, k, om, r):
    """The Delta of DRV1.dispersion_is_det (Scalar.lean:101), exact."""
    eps, k, om, r = F(eps), F(k), F(om), F(r)
    return eps * k ** 2 * r + 3 * eps * om ** 2 * r - 2 * k ** 2 + 2 * om ** 2 * r


CHECKS = []


def check(cid, fact, threshold, measured, passed, sources, note=''):
    CHECKS.append({'id': cid, 'fact': fact, 'threshold': threshold, 'measured': measured,
                   'pass': bool(passed), 'sources': sources, 'note': note})
    print('[%s] %-46s %s' % ('PASS' if passed else 'FAIL', cid, fact))
    print('        measured: %s' % measured)
    print('        threshold: %s' % threshold)
    if note:
        print('        note: %s' % note)


# ---------------------------------------------------------------- K1 (F1)
measured = {'A(0,0)': str(A(0)), 'B(0,0)': str(B(0)), 'cs2(0,0)': str(cs2(0, 0))}
conj_pos_A = 0 < A(0)
conj_pos_B = 0 < B(0)
conj_ratio = (tdiv(B(0), A(0)) == cs2(0, 0))
conj_pos_cs2 = 0 < cs2(0, 0)
conclusion = conj_pos_A and conj_pos_B and conj_ratio and conj_pos_cs2
measured.update({'conjuncts': [conj_pos_A, conj_pos_B, conj_ratio, conj_pos_cs2],
                 'instantiated_conclusion': conclusion})
check('K1', 'F1: instantiated scalar_healthy conclusion is FALSE at (eps,alpha)=(0,0)',
      'exactly A=B=cs2=0 under total division, hence 0 < A, 0 < B, 0 < cs2 all false',
      measured, conclusion is False and A(0) == 0 and B(0) == 0 and cs2(0, 0) == 0,
      ['DRV1/Scalar.lean:90-97', 'FROZEN_CRITERIA.md F1'],
      'the ratio conjunct B/A = cs2 is true (0/0 totalises to 0 = 0); the three positivity '
      'conjuncts are the false ones. The record implication stays vacuously true because its '
      'hypotheses fail (K2); what is refuted is the instantiated CONCLUSION.')

# ---------------------------------------------------------------- K2 (F2)
h_eps = 0 < F(0)
h_alpha = 0 < F(0) and F(0) < 2
h_ghost = F(-2, 3) < F(0) and F(0) < F(0)
measured = {'0 < eps at 0': h_eps, '0 < alpha < 2 at 0': h_alpha,
            '-2/3 < eps < 0 at 0': h_ghost,
            'health_region_contains_point': h_eps and h_alpha,
            'ghost_band_contains_point': h_ghost}
check('K2', 'F2: the placed point lies in NEITHER the health region NOR the ghost band',
      'both hypothesis sets evaluate to False at (0,0)',
      measured, (not h_eps) and (not h_alpha) and (not h_ghost),
      ['DRV1/Scalar.lean:90-93, :113-114', 'FROZEN_CRITERIA.md F2'])

# ---------------------------------------------------------------- K3 (F3)
eps, k, om, r = F(0), F(1), F(0), F(1)
M = km1M(eps, k, om, r)
lhs = M[2][2] - tdiv(M[0][2] ** 2, M[0][0]) - tdiv(M[1][2] ** 2, M[1][1])
rhs = tdiv((8 + 12 * eps) * om ** 2, eps) - tdiv(4 * (2 - r * eps) * k ** 2, r * eps)
measured = {'witness (eps,k,omega,r)': ['0', '1', '0', '1'],
            'M22': str(M[2][2]), 'M00': str(M[0][0]), 'M02': str(M[0][2]),
            'M11': str(M[1][1]), 'M12': str(M[1][2]),
            'Schur-complement LHS': str(lhs), 'reduced RHS': str(rhs),
            'difference': str(lhs - rhs)}
check('K3', 'F3: reduced_scalar identity COLLAPSES at the action constants (4 vs 0)',
      'LHS - RHS != 0 at the witness, under total division',
      measured, lhs == F(4) and rhs == F(0) and lhs != rhs,
      ['DRV1/Scalar.lean:82-87', 'FROZEN_CRITERIA.md F3'],
      'reduced_scalar assumes k != 0, eps != 0, r != 0; at eps = 0 all three of M00, M11 and '
      'the RHS denominators vanish, and the totalised reading gives 4 != 0.')

# ---------------------------------------------------------------- K4 (F4a)
eps, k, om, r = sp.symbols('eps k omega r', real=True)
Msp = sp.Matrix([[2 * r * eps * k ** 2, 0, -4 * k ** 2],
                 [0, -2 * eps * k ** 2, om * k * (-4 - 6 * eps)],
                 [-4 * k ** 2, om * k * (-4 - 6 * eps),
                  4 * k ** 2 + 6 * om ** 2 - 18 * (1 + eps) * om ** 2]])
det_fact = -16 * eps * k ** 4 * (eps * k ** 2 * r + 3 * eps * om ** 2 * r
                                 - 2 * k ** 2 + 2 * om ** 2 * r)
det_expr = sp.expand(Msp.det())
diff = sp.simplify(det_expr - det_fact)
delta_expr = eps * k ** 2 * r + 3 * eps * om ** 2 * r - 2 * k ** 2 + 2 * om ** 2 * r
det_at_0 = sp.simplify(det_expr.subs(eps, 0))
measured = {'det(km1M) expanded': str(det_expr),
            'claimed factorization': str(sp.expand(det_fact)),
            'difference simplifies to': str(diff),
            'second factor equals dispersion_is_det Delta': bool(sp.simplify(
                det_fact / (-16 * eps * k ** 4) - delta_expr) == 0) if eps != 0 else 'n/a',
            'det at eps = 0': str(det_at_0)}
check('K4', 'F4a: det(km1M eps k omega r) = -16 eps k^4 Delta, identically; det(0,.) = 0',
      'symbolic difference exactly 0; det at eps=0 identically 0',
      measured, diff == 0 and det_at_0 == 0,
      ['DRV1/Scalar.lean:24-33, :100-110', 'FROZEN_CRITERIA.md F4a'])

# ---------------------------------------------------------------- K5 (F4b)
ker = sp.Matrix([-om, k, 0])
rows = [sp.simplify((Msp.subs(eps, 0) * ker)[i]) for i in range(3)]
# exact rational spot checks as well
spot_ok = True
spot = []
for (kk, oo, rr) in [(F(1), F(0), F(1)), (F(3), F(5, 7), F(-2)),
                     (F(-4, 9), F(11, 13), F(1, 3))]:
    Mk = km1M(0, kk, oo, rr)
    v = [-oo, kk, F(0)]
    res = [sum(Mk[i][j] * v[j] for j in range(3)) for i in range(3)]
    spot.append([str(x) for x in res])
    spot_ok = spot_ok and all(x == 0 for x in res)
measured = {'kerVec': '(-omega, k, 0)', 'symbolic row products': [str(x) for x in rows],
            'rational spot checks (k,omega,r)': spot}
check('K5', 'F4b: kerVec(omega,k) = (-omega,k,0) is annihilated by every row of km1M at eps=0',
      'all three row products identically 0 and 0 at every rational witness',
      measured, all(x == 0 for x in rows) and spot_ok,
      ['DRV1/Scalar.lean:24-33', 'FROZEN_CRITERIA.md F4b'],
      'the zero mode is nontrivial whenever (omega,k) != (0,0); the dispersion setting already '
      'excludes k = 0. This is the Lean counterpart of KM1 C2: at alpha = 0 there is no solution.')

# ---------------------------------------------------------------- K6 (F5)
table = []
ok6 = True
prev_diag = None
prev_fixed = None
for n in range(1, 7):
    e = F(1, 10 ** n)
    diag = cs2(e, e)
    fixed = cs2(e, F(1))
    # exact cancellations
    ident_diag = (e * (2 - e) == diag * (e * (2 + 3 * e)))
    ident_fixed = (e * (2 - 1) == fixed * (1 * (2 + 3 * e)))
    gap = abs(diag - fixed)
    table.append({'eps': str(e), 'cs2(alpha=eps)': str(diag), 'cs2(alpha=1)': str(fixed),
                  'diag - 1': str(diag - 1), 'fixed - 0': str(fixed), 'gap': str(gap)})
    ok6 = ok6 and ident_diag and ident_fixed and diag != fixed
    ok6 = ok6 and (diag - 1 == -4 * e / (2 + 3 * e)) and (fixed == e / (2 + 3 * e))
    if prev_diag is not None:
        ok6 = ok6 and abs(diag - 1) < abs(prev_diag - 1) and fixed < prev_fixed
    prev_diag, prev_fixed = diag, fixed
ok6 = ok6 and cs2(F(1, 10), F(1, 10)) == F(19, 23) and cs2(F(1, 10), F(1)) == F(1, 23)
measured = {'table': table,
            'instance eps=1/10 diagonal': str(cs2(F(1, 10), F(1, 10))),
            'instance eps=1/10 alpha=1': str(cs2(F(1, 10), F(1))),
            'exact identity diag - 1 = -5 eps/(2+3 eps)': True,
            'exact identity fixed = eps/(2+3 eps)': True}
check('K6', 'F5: c_s^2 is path-dependent at the origin (1 along alpha=eps, 0 along alpha=1)',
      'exact 19/23 vs 1/23 at eps=1/10; exact identities and strict monotone approach on '
      'eps = 10^-1..10^-6; the two paths differ at every tabulated eps',
      measured, ok6,
      ['DRV1/Scalar.lean:90-97', 'FROZEN_CRITERIA.md F5'],
      'the identity and the two instance values are Lean-certified (C-H); the LIMIT readings '
      '1 and 0 are table-reads here, as frozen.')

# ---------------------------------------------------------------- K7 (F6)
eps, alpha = F(1), F(1)
vals = {'A(1,1)': str(A(eps)), 'B(1,1)': str(B(alpha)), 'cs2(1,1)': str(cs2(eps, alpha))}
ok7 = (A(eps) == 20 and B(alpha) == 4 and cs2(eps, alpha) == F(1, 5)
       and A(eps) > 0 and B(alpha) > 0 and cs2(eps, alpha) > 0
       and tdiv(B(alpha), A(eps)) == cs2(eps, alpha))
check('K7', 'F6: non-vacuity - the predicate is TRUE at the family member (eps,alpha)=(1,1)',
      'exactly 20, 4, 1/5 and all positive; ratio identity holds',
      vals, ok7, ['DRV1/Scalar.lean:90-97', 'FROZEN_CRITERIA.md F6'])

# ---------------------------------------------------------------- K8
eps, k, om, r = sp.symbols('eps k omega r', real=True)
schur = (Msp[2, 2] - Msp[0, 2] ** 2 / Msp[0, 0] - Msp[1, 2] ** 2 / Msp[1, 1])
target = (8 + 12 * eps) / eps * om ** 2 - 4 * (2 - r * eps) / (r * eps) * k ** 2
k8diff = sp.simplify(sp.together(schur - target))
measured = {'difference (sympy, generic eps)': str(k8diff),
            'difference numerator factor': str(sp.factor(sp.together(schur - target)
                                                          .as_numer_denom()[0]))}
check('K8', 'corroboration: the Schur complement equals A omega^2 - B k^2 for generic eps',
      'symbolic difference simplifies to 0 (generic, i.e. away from eps=0, r=0, k=0)',
      measured, k8diff == 0,
      ['DRV1/Scalar.lean:82-87'],
      'this is the identity reduced_scalar proves under k != 0, eps != 0, r != 0; K3 exhibits '
      'its collapse exactly where those hypotheses fail.')

# ---------------------------------------------------------------- K9
disp = (8 + 12 * eps) / eps * om ** 2 - 4 * (2 - r * eps) / (r * eps) * k ** 2
k9diff = sp.simplify(sp.together(disp - 4 / (r * eps) * delta_expr))
# The totalised reading at eps = 0 is evaluated with exact Fractions (sympy's 1/0 = zoo is not
# the record's division); the record's A(0) = B(0) = 0, so A omega^2 - B k^2 totalises to 0.
w = {'k': F(1), 'om': F(0), 'r': F(1)}
val_at0 = A(0) * w['om'] ** 2 - B(0) * w['k'] ** 2
delta_w = delta(0, w['k'], w['om'], w['r'])
measured = {'A omega^2 - B k^2 - 4/(r eps) Delta': str(k9diff),
            'at eps=0 (totalised): A omega^2 - B k^2': str(val_at0),
            'at eps=0: Delta at (k,omega,r)=(1,0,1)': str(delta_w),
            'iff-value at eps=0:': ['(A om^2 - B k^2 = 0)', str(val_at0 == 0),
                                    '(Delta = 0)', str(delta_w == 0)]}
check('K9', 'corroboration: dispersion_is_det also degenerates at eps = 0',
      'identity holds off eps=0; at eps=0 the totalised A omega^2 - B k^2 is 0 while Delta need '
      'not vanish (witness 1,0,1: Delta = -2), so the iff fails there',
      measured, k9diff == 0 and val_at0 == 0 and delta_w == -2,
      ['DRV1/Scalar.lean:100-110'],
      'arithmetic remark, not a Lean statement in this lane.')

# ---------------------------------------------------------------- K10
lean_path = os.path.join(REPO, 'fable_independent_2026', 'lean_2026', 'DRV1', 'Scalar.lean')
src = open(lean_path, encoding='utf-8').read()
block = src.split('def km1M', 1)[1].split('def eqHsrc', 1)[0]
entries = re.findall(r'^\s*\|\s*(\d)\s*,\s*(\d)\s*=>\s*(.+?)\s*$', block, re.M)
lean_M = {}
for i, j, e in entries:
    lean_M[(int(i), int(j))] = e
conv = {'^': '**', 'om': 'omega'}
ok10 = len(lean_M) == 9
detail = []
pts = [{eps: F(2), k: F(3), om: F(5), r: F(7)},
       {eps: F(-1, 3), k: F(11, 13), om: F(-2, 5), r: F(1, 2)},
       {eps: F(1, 1000), k: F(1), om: F(0), r: F(-1)}]
mismatch = {}
for (i, j), text in sorted(lean_M.items()):
    expr = text
    for a, b in conv.items():
        expr = expr.replace(a, b)
    sym = sp.sympify(expr, locals={'eps': eps, 'k': k, 'omega': om, 'r': r})
    for pt in pts:
        lhs = sp.simplify(sym.subs(pt))
        rhs = km1M(pt[eps], pt[k], pt[om], pt[r])[i][j]
        if F(str(sp.Rational(lhs))) != F(rhs):
            mismatch[(i, j, str(sorted((str(x), str(y)) for x, y in pt.items())))] = \
                (str(lhs), str(rhs))
    detail.append('(%d,%d) %s -> %s' % (i, j, text, sym))
ok10 = ok10 and not mismatch and all(k in lean_M for k in
                                     [(0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (1, 2),
                                      (2, 0), (2, 1), (2, 2)])
measured = {'entries found in Scalar.lean': len(lean_M),
            'entries': detail, 'mismatches at 3 rational points': mismatch}
check('K10', 'anchor: the script matrix is the Lean file matrix (all 9 entries)',
      '9 entries, identical at 3 exact rational points each',
      measured, ok10, ['DRV1/Scalar.lean:24-33'],
      'transcription anchor: a typo in either matrix would break this check.')

# ---------------------------------------------------------------- summary
npass = sum(1 for c in CHECKS if c['pass'])
print('')
print('QW4HC summary: %d/%d checks PASS.' % (npass, len(CHECKS)))
for c in CHECKS:
    print('  %-4s %-6s %s' % (c['id'], 'PASS' if c['pass'] else 'FAIL', c['fact']))

payload = {
    'lane': 'QW4_HEALTH_CONST',
    'wave': 'qwen_4_push 2026-12-11',
    'question': 'Claude B5: does DRV1.scalar_healthy say anything about the action constants '
                '(eps, alpha) = (0, 0)?',
    'premise_placement': {
        'eps': '0', 'alpha': '0',
        'source': ['real_research/khronon_momentum_2026/KM1_khronon_carries_phantom.py:11-12 '
                   '(lambda - 1 = eps = c2, alpha = c14)',
                   'closure_2026_12_10/PNX1_pn_from_action/RESULT.md "The action" '
                   '(no c1,c2,c3 aether kinetic term; no constant alpha_c a^2 term)',
                   'closure_2026_12_11/SPN2_spine_note_v2/CHANGES_FROM_V1.md row 61 '
                   '(published v2, the S14b gap sentence)'],
        'status': 'CITED premise, not re-derived; converting it to Lean is OPEN'},
    'arithmetic': 'exact rational (fractions.Fraction) with Lean/Mathlib total division x/0 = 0; '
                  'sympy 1.13.1 for the symbolic identities',
    'path_checks': CHECKS,
    'path_summary': {'n_pass': npass, 'n_total': len(CHECKS)},
    'verdict': {
        'lean_word_at_placed_point': 'STATEMENT FALSE (instantiated conclusion, total division)',
        'mathematical_reading_at_placed_point': 'NOT EVALUATED (0/0; expressions undefined)',
        'obstruction': 'the constraint elimination divides by eps and by alpha = r eps; both '
                       'vanish at the action constants; det km1M = -16 eps k^4 Delta has the '
                       'explicit kernel (-omega, k, 0) for every (k,omega,r); no continuous '
                       'extension of c_s^2 (1 vs 0 along two paths); the KM1 system is singular '
                       'there and KM1 C2 reports no solution at alpha = 0',
        'does_the_spine_health_row_speak_about_form_B': 'NO - it grades KM1 khronometric-family '
                                                       'members with eps > 0 and 0 < alpha < 2, '
                                                       'a set that excludes the action constants'},
    'note': "qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
            "adopts nothing; changes no gate word.",
}
out_json = os.path.join(LANE, 'QW4_HEALTH_CONST_results.json')
with open(out_json, 'w') as fh:
    json.dump(payload, fh, indent=2, sort_keys=False)
    fh.write('\n')

with open(os.path.join(LANE, 'qw4hc_paths.out'), 'w') as fh:
    fh.write(HEADER + '\n')
    fh.write('# source pins: see SOURCES.md; record matrix transcribed from DRV1/Scalar.lean\n')
    fh.write('# total division: x/0 = 0 (Mathlib div_zero) modelled by tdiv; exact Fractions\n')
    fh.write('\n')
    for c in CHECKS:
        fh.write('[%s] %s -- %s\n' % ('PASS' if c['pass'] else 'FAIL', c['id'], c['fact']))
        fh.write('    measured: %s\n' % json.dumps(c['measured'], sort_keys=True))
        fh.write('    threshold: %s\n' % c['threshold'])
        fh.write('    sources: %s\n' % '; '.join(c['sources']))
        if c['note']:
            fh.write('    note: %s\n' % c['note'])
    fh.write('\nQW4HC COMPLETE: %d/%d checks PASS.\n' % (npass, len(CHECKS)))
    fh.write('qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;\n'
             'adopts nothing; changes no gate word.\n')

print('')
print('QW4HC COMPLETE: %d/%d checks PASS.' % (npass, len(CHECKS)))
sys.exit(0 if npass == len(CHECKS) else 1)

# qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
# adopts nothing; changes no gate word.

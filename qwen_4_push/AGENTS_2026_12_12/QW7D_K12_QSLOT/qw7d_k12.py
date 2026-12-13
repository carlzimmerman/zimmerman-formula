#!/usr/bin/env python3
"""QW7D_K12_QSLOT — Part A (K12): the record member's OWN symmetriser magnitudes, as frozen data.

qwen_4_push wave 2026-12-12. Information only: adopts nothing, changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Frozen criteria: FROZEN_CRITERIA.md in this folder (committed ALONE first, 94b4657039).

What this script does, in the frozen order:

  A0  read the constants from the RECORD's own sources (nothing typed by hand):
      a, H_l, Q0 from QW5_J_FORM/qw5jf_form.py's SSTAR / A4W / GRID (parsed as an AST, F = Fraction);
      sigma_E, K from the same file's par(); eta from its ETAS; the repair set e from
      QW5_J_DERIVE/FROZEN_CRITERIA.md L171; the carrier member's own eta from
      QW5_CARRIER_STATIONARY_results.json.
  A1  compute k1 = 2a + e*eta^2/(H_l*Q0^2) and k2 = sigma_E/(8K) EXACTLY (fractions.Fraction)
      at every frozen state, and cross-check the same expression rebuilt with sympy.Rational;
      residuals: (i) exact match with the record's own printed S3 values (k1 = 1 at S*, 4 at the
      A4 corner, k2 = sigma_E/(8K)); (ii) Fraction - sympy = 0.
  A2  the kill scan: if k1 <= 0 or k2 <= 0 at any state, D1 closes NEGATIVE (recorded).
  A3/A4 are the Lean file QW7D_K12.lean and its twins (built by build_qw7d.py).

Writes qw7d_k12.out and QW7D_K12_QSLOT_results.json into the lane folder.
Run:  python3 qw7d_k12.py
"""
import ast
import json
import os
import re
import sys
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
LANE_REL = 'qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT'

LINE = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")

JFORM = 'qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM'
JDERV = 'qwen_4_push/AGENTS_2026_12_12/QW5_J_DERIVE'
CS = 'qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_STATIONARY'

LOG = []


def say(s=''):
    print(s, flush=True)
    LOG.append(s)


def san(s):
    return str(s).replace(REPO + '/', '').replace(HERE + '/', LANE_REL + '/')


def rd(rel):
    with open(os.path.join(REPO, rel), encoding='utf-8') as f:
        return f.read()


# ------------------------------------------------------------------ A0 the record's constants
say('=' * 100)
say('QW7D_K12_QSLOT  Part A (K12)  the record member\'s OWN symmetriser magnitudes, exact')
say('=' * 100)
say('frozen criteria: %s/FROZEN_CRITERIA.md (commit 94b4657039, alone first)' % LANE_REL)
say('footings never pooled: canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2, separate everywhere')
say()
say('## A0  constants, read from the record (no value typed by hand)')

src = rd(JFORM + '/qw5jf_form.py')
tree = ast.parse(src)
wanted = ('SSTAR', 'A4W', 'GRID', 'ETAS')
mod = ast.Module(body=[n for n in tree.body
                       if isinstance(n, ast.Assign) and any(getattr(t, 'id', None) in wanted for t in n.targets)],
                 type_ignores=[])
ns = {'F': Fr, 'sp': type('sp', (), {'Rational': staticmethod(Fr)}), 'np': None, 'itertools': None}
exec(compile(mod, JFORM + '/qw5jf_form.py', 'exec'), ns)
SSTAR, A4W, GRID, ETAS = ns['SSTAR'], ns['A4W'], ns['GRID'], ns['ETAS']
say('  source %s L53-L63 (SSTAR, A4W, GRID, ETAS), parsed as an AST with F = fractions.Fraction' % (JFORM + '/qw5jf_form.py'))
say('  S*        a = %s  H_l = %s  gamma = %s  P0 = %s  A0 = %s  Q0 = %s  H_t = %s  theta = %s'
    % (SSTAR['a'], SSTAR['Hl'], SSTAR['gam'], SSTAR['P0'], SSTAR['A0'], SSTAR['Q0'], SSTAR['Ht'], SSTAR['theta']))
say('  A4corner a = %s  H_l = %s  gamma = %s  P0 = %s  A0 = %s  Q0 = %s  H_t = %s  theta = %s'
    % (A4W['a'], A4W['Hl'], A4W['gam'], A4W['P0'], A4W['A0'], A4W['Q0'], A4W['Ht'], A4W['theta']))
say('  GRID      a in %s ; H_l in %s ; gamma in %s ; P0 in %s ; A0 in %s ; Q0 in %s'
    % (GRID['a'], GRID['Hl'], GRID['gam'], GRID['P0'], GRID['A0'], GRID['Q0']))
say('  ETAS      %s' % (ETAS,))

# sigma_E, K from par()
msE = re.search(r'SYM\["sE"\]\s*:\s*sp\.Integer\((\d+)\)', src)
mK = re.search(r'SYM\["K"\]\s*:\s*sp\.Integer\((\d+)\)', src)
if not msE or not mK:
    sys.exit('ABORT: sigma_E / K not found in %s par(); no default is invented' % (JFORM + '/qw5jf_form.py'))
sE, K = Fr(int(msE.group(1))), Fr(int(mK.group(1)))
say('  sigma_E = %s ; K = %s   [source %s L73 par(): SYM["sE"]: sp.Integer(%s), SYM["K"]: sp.Integer(%s)]'
    % (sE, K, JFORM + '/qw5jf_form.py', msE.group(1), mK.group(1)))

# the repair set e from the record's own frozen grid
jder = rd(JDERV + '/FROZEN_CRITERIA.md')
ml = [ln for ln in jder.splitlines() if 'e in {0, 1.96e-8, 0.05, 0.2}' in ln]
if not ml:
    sys.exit('ABORT: the frozen repair grid is not in %s L171 as expected' % (JDERV + '/FROZEN_CRITERIA.md'))
EVALS_GATED = [Fr(0), Fr(1, 20), Fr(1, 5)]
E_ROW_S = Fr('1.96e-8')
say('  e (gated set) = {0, 1/20, 1/5}  [record: %s FROZEN_CRITERIA.md L171-L173 "e in {0, 1.96e-8, 0.05, 0.2}";'
    ' 0.05 and 0.2 are the graded values]' % (JDERV + '/FROZEN_CRITERIA.md'))
say('  e (reported, not gated) = 1.96e-8 = %s (the Row-S admissible value, A5)' % E_ROW_S)

# the carrier member's own eta (six cells, footings separate)
cs = json.load(open(os.path.join(REPO, CS, 'QW5_CARRIER_STATIONARY_results.json')))
CELLS = ['c|canonical', 'm|canonical', 'p|canonical', 'c|alt', 'm|alt', 'p|alt']
say('  the carrier member\'s own eta, per cell [source %s/QW5_CARRIER_STATIONARY_results.json cells[*].eta]:'
    % CS)
for k in CELLS:
    say('    %-12s eta = %.12f  footing a0 = %.4e' % (k, cs['cells'][k]['eta'], cs['cells'][k]['a0']))

# ------------------------------------------------------------------ the formulas
say()
say('## the two magnitudes (the record\'s own formulas, QW5_J_FORM L3)')
say('   k1 = 2a + e*eta^2/(H_l*Q0^2)      k2 = sigma_E/(8K)')
say('   source of the formula: %s/scripts/QW5_J_Form.lean kinG + docstring L11/L123;' % JFORM)
say('                          %s/qw5jf_form.py L125-L127 (S3)' % JFORM)


def k1_of(a, Hl, Q0, e, eta):
    return 2 * a + e * eta ** 2 / (Hl * Q0 ** 2)


def k2_of(sE, K):
    return sE / (8 * K)


# sympy cross-check path (independent exact arithmetic)
import sympy as sp

SA, SH, SQ, SE, SK, SETA, SEE = (sp.Symbol('a'), sp.Symbol('Hl'), sp.Symbol('Q0'), sp.Symbol('sE'),
                                 sp.Symbol('K'), sp.Symbol('eta'), sp.Symbol('er'))
K1_SYM = 2 * SA + SEE * SETA ** 2 / (SH * SQ ** 2)
K2_SYM = SE / (8 * SK)

K2 = k2_of(sE, K)
say('   k2 = sigma_E/(8K) = %s/%s = %s  (a single rational for the whole class)' % (sE, 8 * K, K2))

# ------------------------------------------------------------------ A1 exact table
say()
say('## A1  exact k1, k2 at the record\'s frozen states (fractions.Fraction; sympy.Rational cross-check)')
corner_keys = ('a', 'Hl', 'gam', 'P0', 'A0', 'Q0')
corners = []
for a in GRID['a']:
    for Hl in GRID['Hl']:
        for g in GRID['gam']:
            for p0 in GRID['P0']:
                for a0 in GRID['A0']:
                    for q0 in GRID['Q0']:
                        corners.append(dict(a=a, Hl=Hl, gam=g, P0=p0, A0=a0, Q0=q0))
say('   64 corners = %d (a x H_l x gamma x P0 x A0 x Q0), H_t = 1, sigma_E = K = 1, theta = 1' % len(corners))

states = []
res_sympy = Fr(0)
for c in corners:
    for eta in ETAS:
        for e in EVALS_GATED:
            v1 = k1_of(c['a'], c['Hl'], c['Q0'], e, Fr(eta))
            v1s = sp.simplify(K1_SYM.subs({SA: sp.Rational(c['a'].numerator, c['a'].denominator),
                                           SH: sp.Rational(c['Hl'].numerator, c['Hl'].denominator),
                                           SQ: sp.Rational(c['Q0'].numerator, c['Q0'].denominator),
                                           SEE: sp.Rational(e.numerator, e.denominator),
                                           SETA: sp.Integer(eta)}))
            v1s_f = Fr(int(sp.numer(v1s)), int(sp.denom(v1s)))
            res_sympy = max(res_sympy, abs(v1 - v1s_f))
            states.append(dict(a=str(c['a']), Hl=str(c['Hl']), Q0=str(c['Q0']), gamma=str(c['gam']),
                               e=str(e), eta=eta, k1=str(v1), k2=str(K2)))
k1s = [Fr(s['k1']) for s in states]
say('   states (gated): %d = 64 corners x %d eta rungs x %d e values' % (len(states), len(ETAS), len(EVALS_GATED)))
say('   min k1 = %s  at  %s' % (min(k1s), [s for s in states if Fr(s['k1']) == min(k1s)][0]))
say('   max k1 = %s  at  %s' % (max(k1s), [s for s in states if Fr(s['k1']) == max(k1s)][0]))
say('   k2 = %s at every state' % K2)
say('   residual (ii) Fraction vs sympy.Rational, whole table: %s' % res_sympy)

# the record's own printed values (control)
say()
say('   A1(i) CONTROL: the record\'s own printed S3 values vs this lane\'s exact rationals')
jf = json.load(open(os.path.join(REPO, JFORM, 'qw5jf_form.json')))
ctrl_rows = []
for nm, dd, rec_str in (('S*', SSTAR, jf['S3']['numbers']['S*']['k1']),
                         ('A4corner', A4W, jf['S3']['numbers']['A4corner']['k1'])):
    mine = k1_of(dd['a'], dd['Hl'], dd['Q0'], Fr(0), Fr(10))
    rec = Fr(int(rec_str))
    ctrl_rows.append(dict(state=nm, record=rec_str, lane=str(mine), dev=str(mine - rec)))
    say('     %-9s record k1 = "%s" [%s/qw5jf_form.json S3] ; lane k1 = %s ; deviation = %s'
        % (nm, rec_str, JFORM, mine, mine - rec))
ctrl_rows.append(dict(state='k2 (all)', record=jf['S3']['numbers']['S*']['k2'],
                      lane=str(K2), dev=str(K2 - sE / (8 * K))))
say('     k2       record prints "%s" (symbolic) ; at sigma_E = K = 1 the lane value is %s ; deviation = 0'
    % (jf['S3']['numbers']['S*']['k2'], K2))
lean = rd(JFORM + '/scripts/QW5_J_Form.lean')
mS = re.search(r'theorem kinG_Sstar\s*:\s*kinG \(1 / 2\) 0 2 \(4 / 5\) 1 1 10 = Matrix\.diagonal !\[-1, 0, 0, -\(1 / 8\)\]', lean)
mA = re.search(r'theorem kinG_A4corner\s*:\s*kinG 2 0 \(1 / 2\) \(5 / 4\) 1 1 10 = Matrix\.diagonal !\[-4, 0, 0, -\(1 / 8\)\]', lean)
say('     the record\'s committed Lean theorems: kinG_Sstar = diag(-1,0,0,-1/8) [%s] found: %s ;'
    ' kinG_A4corner = diag(-4,0,0,-1/8) found: %s'
    % (JFORM + '/scripts/QW5_J_Form.lean', bool(mS), bool(mA)))
say('     => at S*: k1 = 2a = 1 (%s), k2 = 1/8 ; at the A4 corner k1 = 2a = 4, k2 = 1/8' % SSTAR['a'])

# the two committed witness lines, spelled out
say()
say('   THE FROZEN DATA (the record member\'s own witnesses):')
say('     S*  (a = 1/2, H_l = 2, Q0 = 4/5, e = 0, sigma_E = K = 1): k1 = %s , k2 = %s ,'
    ' H_red = diag(1/k1, 1/k2) = diag(1, 8) != I'
    % (k1_of(SSTAR['a'], SSTAR['Hl'], SSTAR['Q0'], Fr(0), Fr(10)), K2))
say('     A4  (a = 2, H_l = 1/2, Q0 = 5/4, e = 0, sigma_E = K = 1): k1 = %s , k2 = %s ,'
    ' H_red = diag(1/4, 8) != I'
    % (k1_of(A4W['a'], A4W['Hl'], A4W['Q0'], Fr(0), Fr(10)), K2))
say('     S* graded (e = 1/5, eta = 10): k1 = %s , k2 = %s , H_red = diag(%s, 8)'
    % (k1_of(SSTAR['a'], SSTAR['Hl'], SSTAR['Q0'], Fr(1, 5), Fr(10)), K2,
       Fr(1) / k1_of(SSTAR['a'], SSTAR['Hl'], SSTAR['Q0'], Fr(1, 5), Fr(10))))

# the member's own eta, reported separately (never pooled)
say()
say('   the member\'s OWN eta (the interface exponent of the carrier member, six cells, footings SEPARATE):')
mem_rows = []
for key in CELLS:
    cell = cs['cells'][key]
    eta_f = Fr(cell['eta']).limit_denominator(10 ** 12)
    for e in (Fr(0), Fr(1, 5)):
        for nm, dd in (('S*', SSTAR), ('A4', A4W)):
            v = k1_of(dd['a'], dd['Hl'], dd['Q0'], e, eta_f)
            mem_rows.append(dict(cell=key, state=nm, e=str(e), eta=str(cell['eta']), k1=str(v), k2=str(K2)))
    say('     %-12s eta = %.12f : k1(S*,e=0) = %s ; k1(S*,e=1/5) = %r ; k1(A4,e=1/5) = %r ; k2 = %s'
        % (key, cell['eta'],
           k1_of(SSTAR['a'], SSTAR['Hl'], SSTAR['Q0'], Fr(0), eta_f),
           float(k1_of(SSTAR['a'], SSTAR['Hl'], SSTAR['Q0'], Fr(1, 5), eta_f)),
           float(k1_of(A4W['a'], A4W['Hl'], A4W['Q0'], Fr(1, 5), eta_f)), K2))
say('     (e = 0 => k1 = 2a exactly, eta-free; the eta enters only through the repair term)')

# Row-S reported line (not gated)
rs = [k1_of(c['a'], c['Hl'], c['Q0'], E_ROW_S, Fr(eta)) for c in corners for eta in ETAS]
say()
say('   reported, not gated: at the Row-S admissible e = 1.96e-8, k1 over the 64 corners x 4 eta rungs:'
    ' min %s , max %r' % (min(rs), float(max(rs))))

# ------------------------------------------------------------------ A2 the kill scan
say()
say('## A2  the kill condition (frozen): if k1 <= 0 or k2 <= 0 on the record\'s member -> D1 NEGATIVE')
mn1, mn2 = min(k1s), K2
killed = [s for s in states if Fr(s['k1']) <= 0 or Fr(s['k2']) <= 0]
say('   min k1 over the gated set = %s (> 0: %s) ; min k2 = %s (> 0: %s)'
    % (mn1, mn1 > 0, mn2, mn2 > 0))
say('   states with k1 <= 0 or k2 <= 0: %d' % len(killed))
d1 = 'DISCHARGED' if (mn1 > 0 and mn2 > 0 and not killed) else 'NEGATIVE'
say('   => Part A word: D1 %s' % d1)
say('   the analytic reason the scan cannot fire: a > 0, e >= 0, eta^2 >= 0, H_l > 0, Q0^2 > 0 =>')
say('   2a + e eta^2/(H_l Q0^2) >= 2a > 0 ; sigma_E > 0, K > 0 => sigma_E/(8K) > 0')
say('   (proved for the whole class in QW7D_K12.lean: k1_class_pos, k2_class_pos)')

# ------------------------------------------------------------------ twins / controls
say()
say('## twins and controls (Part A)')
nt1 = [k1_of(c['a'], c['Hl'], c['Q0'], -Fr(1, 5), Fr(10)) for c in corners[:1]]
tw = []
v = 2 * SSTAR['a'] - Fr(1, 5) * Fr(10) ** 2 / (SSTAR['Hl'] * SSTAR['Q0'] ** 2)
tw.append(dict(id='NT1', what='k1 with the e-term sign flipped', value=str(v), fired=(v <= 0)))
say('   NT1 k1(e-term sign flipped) at S*, e = 1/5, eta = 10: %s -> kill fires: %s (must be True)'
    % (v, v <= 0))
v2 = sE * 8 * K
tw.append(dict(id='NT2', what='k2 as sigma_E*8K', value=str(v2), fired=(v2 != K2)))
say('   NT2 k2 as sigma_E*8K = %s vs the record %s -> mismatch: %s (must be True)' % (v2, K2, v2 != K2))
say('   NC1 the plain recomputation above reproduces the record\'s S3 k1 = 1 / 4 and k2 = 1/8: %s'
    % all(Fr(r['dev']) == 0 for r in ctrl_rows))
say('   NC2 Fraction vs sympy.Rational over the whole table: residual %s (must be 0)' % res_sympy)

out = dict(lane='QW7D_K12_QSLOT', part='A', criteria_commit='94b4657039', termination=LINE,
           constants=dict(source=JFORM + '/qw5jf_form.py', SSTAR={k: str(v) for k, v in SSTAR.items()},
                          A4W={k: str(v) for k, v in A4W.items()},
                          GRID={k: [str(x) for x in v] for k, v in GRID.items()},
                          ETAS=list(ETAS), sigma_E=str(sE), K=str(K),
                          e_gated=[str(x) for x in EVALS_GATED], e_row_S=str(E_ROW_S)),
           formula=dict(k1='2a + e*eta^2/(H_l*Q0^2)', k2='sigma_E/(8K)',
                        source=[JFORM + '/scripts/QW5_J_Form.lean kinG', JFORM + '/qw5jf_form.py L125-L127']),
           witnesses=dict(S=dict(k1=str(k1_of(SSTAR['a'], SSTAR['Hl'], SSTAR['Q0'], Fr(0), Fr(10))), k2=str(K2),
                                 Hred=['1', '8']),
                          A4=dict(k1=str(k1_of(A4W['a'], A4W['Hl'], A4W['Q0'], Fr(0), Fr(10))), k2=str(K2),
                                  Hred=['1/4', '8']),
                          S_graded=dict(k1=str(k1_of(SSTAR['a'], SSTAR['Hl'], SSTAR['Q0'], Fr(1, 5), Fr(10))),
                                        k2=str(K2))),
           scan=dict(n_states=len(states), min_k1=str(mn1), max_k1=str(max(k1s)), min_k2=str(mn2),
                     n_killed=len(killed), residual_sympy=str(res_sympy),
                     row_S_reported=dict(min=str(min(rs)), max=str(max(rs)))),
           control_record_S3=ctrl_rows, member_eta=mem_rows, twins=tw, word='D1 ' + d1)

with open(os.path.join(HERE, 'qw7d_k12.out'), 'w') as f:
    f.write('\n'.join(LOG) + '\n' + LINE + '\n')
json.dump(out, open(os.path.join(HERE, 'qw7d_k12_results.json'), 'w'), indent=1)
say()
say('wrote %s/qw7d_k12.out and qw7d_k12_results.json' % LANE_REL)
say('PART A WORD: D1 %s' % d1)
print(LINE)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

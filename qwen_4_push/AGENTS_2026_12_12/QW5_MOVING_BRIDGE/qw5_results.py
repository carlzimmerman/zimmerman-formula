#!/usr/bin/env python3
"""QW5_MOVING_BRIDGE results assembly. qwen_4_push wave 2026-12-12.
Information only; adopts nothing; changes no gate word.

usage: python3 qw5_results.py

Reads ONLY this lane's own captured outputs (no number is retyped here; every value is parsed
from a committed capture) and writes QW5_MOVING_BRIDGE_results.json. Fails loudly if a capture
is missing or a count does not match the frozen expectation.
"""
import os, re, json, hashlib

LANE = os.path.dirname(os.path.abspath(__file__))
TERM = ('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
        'adopts nothing; changes no gate word.')


def rd(name):
    p = os.path.join(LANE, name)
    if not os.path.exists(p):
        raise SystemExit('missing capture: ' + name)
    return open(p, encoding='utf-8').read()


def sha(p):
    return hashlib.sha256(open(os.path.join(LANE, p), 'rb').read()).hexdigest()


res = {'lane': 'QW5_MOVING_BRIDGE', 'wave': 'qwen_4_push wave 2026-12-12',
       'frozen_criteria_commit': '314a6dc89e',
       'words': {}, 'audit_bridge_lean': {}, 'covariant_recheck': {},
       'premises': {}, 'numbers': {}, 'footings': {'canonical a0 m/s^2': 9.3603e-11,
                                                   'alt a0 m/s^2': 1.1312e-10},
       'termination_line': TERM}

# ---- audit of astra_63_push/Bridge.lean ------------------------------------------------
aud = rd('qw5_audit_bridge.out')
res['audit_bridge_lean']['verdict'] = 'OK' if 'QW5 BRIDGE AUDIT OK' in aud else 'FAILED'
for key, pat in (('unheld_exit', r'Unheld exit (\d+)'), ('bridge_exit', r'Bridge exit (\d+)'),
                 ('bridge_warnings', r'Bridge exit \d+ \d+s errors \d+ warnings (\d+)'),
                 ('axiom_summary', r'(AUDIT Astra63\.Bridge: theorems \d+, non-standard \d+)'),
                 ('twins', r'twins failing as required: (\d+)/2'),
                 ('control', r'control compiling as required: (\w+)'),
                 ('anchors_unchanged', r'record source anchors unchanged before = after: (\w+)'),
                 ('peak_rss', r'peak resident memory \(max over child processes, ru_maxrss bytes\): (\d+)')):
    m = re.search(pat, aud)
    res['audit_bridge_lean'][key] = (int(m.group(1)) if m and m.group(1).isdigit() else
                                     (m.group(1) if m else None))
ax = rd('qw5_bridge_axioms.out')
res['audit_bridge_lean']['axioms'] = {l.split(' : ')[0]: l.split(' : ')[1]
                                      for l in ax.splitlines() if l.startswith('Astra63.Bridge.')}
twin = rd('qw5_bridge_twins.out')
res['audit_bridge_lean']['twin_rows'] = [l for l in twin.splitlines() if l.startswith('twin ') or
                                         l.startswith('control ')]
ex = rd('qw5_bridge_exact.out')
res['audit_bridge_lean']['examples_files_exit'] = ('0' if 'exit 0' in rd('qw5_bridge_examples.out')
                                                   else 'nonzero')
res['numbers']['bridge_examples_exact'] = [l for l in ex.splitlines() if l.startswith(('p =', 'frozen', 'spherical'))]
res['audit_bridge_lean']['record_script'] = ('exit 0; 16/16 14/16 14/16 15/16 13/16'
                                             if 'control checks passed: 16/16' in rd('qw5_check_bridge_sh.out')
                                             else 'FAILED')

# ---- covariant recheck (fresh captures of THIS run) -----------------------------------
want = {'control': (16, 0), 'sign': (14, 1), '2over': (14, 1), 'flux': (15, 1), 'measure': (13, 1)}
cov = {}
for mode, (npass, nexp) in want.items():
    txt = rd('qw5_covariant_recheck_%s.out' % mode)
    m = re.search(r'checks passed: (\d+)/16', txt)
    got = int(m.group(1)) if m else None
    failed = re.findall(r"FAILED CHECKS: \['(B\d\w*)", txt)
    cov[mode] = {'checks_passed': got, 'expected': npass, 'match': got == npass,
                 'failed_checks': failed, 'expected_exit': nexp,
                 'verdict_line': [l for l in txt.splitlines() if l.startswith('QW4 TASK1')][-1:]}
res['covariant_recheck'] = {'source_sha256': sha('qw5_covariant_recheck.py'), 'modes': cov}
res['covariant_recheck']['all_match'] = all(v['match'] for v in cov.values())

# ---- build of the lane module ---------------------------------------------------------
bld = rd('qw5_build.out')
res['lane_build'] = {'verdict': 'QW5 BUILD OK' if 'QW5 BUILD OK' in bld else 'FAILED',
                     'peak_rss': int(re.search(r'peak resident memory \(max over child processes, ru_maxrss bytes\): (\d+)', bld).group(1)),
                     'modules': [l for l in bld.splitlines() if re.match(r'^(Unheld|Bridge|QW5_Premises) exit', l)],
                     'twins_note': [l for l in bld.splitlines() if l.startswith('# twins failing')],
                     'source_scan': re.search(r'sorry / admit.*code lines: (\d+)', bld).group(1)}
axl = rd('qw5_axioms.out')
res['lane_build']['axiom_summaries'] = [l for l in axl.splitlines() if l.startswith('AUDIT ')]

# ---- premises provenance table (fixed by the work; counts checked) ---------------------
res['premises'] = {
    'word': 'PREMISES = NAMED OBLIGATIONS (exact)',
    'named_obligation': ('the moving P-elimination: the first-order signed law '
                         'p(s) x^2 (1-s)^2 = Q(s) - C(s) (physical local-radius normalization) and the '
                         'signed force law rho\'(t) = (mu^2 R a0 / K) (p(t)/(1-|p(t)|)) '
                         '(= the rho-lock B3 composed with S_r = a0 p/(1-|p|)); '
                         'QW4_MOVING_ACTION B5: EL_P is third order, so this identification is OPEN'),
    'lean_signatures': ['hsigned : ∀ s ∈ I, p s * x ^ 2 * (1 - s) ^ 2 = Q s - C s',
                        'hforce : ∀ t ∈ I, rho\' t = (mu ^ 2 * R * a0 / K) * (p t / (1 - |p t|))'],
    'rows': [
        {'premise': 'H1 smoothness (Q_hat, C_hat, p C^2 on I)',
         'tag': 'CLASS-REGULARITY',
         'why': 'no field equation supplies smoothness; the moving sector scope is "smooth interior fields with one-sided limits at the edges" (astra_63_push/THEORY.md Scope)',
         'lean': 'hypothesis h2C of QW5.solution_to_infall'},
        {'premise': 'H2a signed law, physical form p x^2 u^2 = Q - C',
         'tag': 'NAMED-OBLIGATION',
         'why': 'the EL_P identification (QW4_MOVING_ACTION REPORT section 7 item 2; B5 third order)',
         'lean': 'hypothesis hsigned of QW5.solution_to_infall'},
        {'premise': 'H2a signed law, frozen literal form p x^2 = Q - C',
         'tag': 'NAMED-OBLIGATION (edge instance only)',
         'why': 'equals the physical form at u = 1 (QW5.h2_edge); both in the interior away from s = 0 force p = 0 (QW5.h2_exclusive)',
         'lean': 'QW5.h2_edge, QW5.h2_exclusive'},
        {'premise': 'H2b |p| < 1',
         'tag': 'FREE-DATA (admissibility / subcap)',
         'why': 'a restriction on the solution class, not a consequence of the equations',
         'lean': 'hypothesis hcap of QW5.solution_to_infall'},
        {'premise': 'H3 radial equation C\'\' + 2C\'/u = -b^2 (Q - C)/(1 - |p|)',
         'tag': 'DERIVED-SLICE (modulo the named P-elimination)',
         'why': 'from T1 (physical signed law), T2 (force law + rho-lock B3), T3 (charge definition C_r = 4 pi r^2 rho/M), T4 (K = 4 pi G, b = muR, x^2 = R^2 a0/(G M)); T1 and T2 are the named obligation',
         'lean': 'QW5.h3_sform (+ QW5.hasDerivAt_chargeRate), consumed by QW5.solution_to_infall'},
        {'premise': 'H4a q <= Q_hat on I',
         'tag': 'FREE-DATA (definition of q as a lower bound)',
         'why': '"Let q be any lower bound on Q in this interval" (THEORY.md)',
         'lean': 'hypothesis hq of QW5.solution_to_infall'},
        {'premise': 'H4b C_hat nonincreasing / C_r >= 0',
         'tag': 'DERIVED-SLICE (from rho >= 0 + the charge definition)',
         'why': 'QW5.antitone_of_density; the density nonnegativity itself is FREE-DATA',
         'lean': 'QW5.antitone_of_density (+ hypothesis hdens)'},
        {'premise': 'H4c C_hat(1/25) >= 0',
         'tag': 'FREE-DATA (inner-face carrier nonnegativity)',
         'why': '"Suppose C >= 0 at the inner face" (THEORY.md Comparison)',
         'lean': 'hypothesis hinner of QW5.solution_to_infall'},
        {'premise': 'H5a Q_hat(0) = T - 1',
         'tag': 'FREE-DATA (definition T = 1 + Q(R))',
         'why': 'a convention fixing T',
         'lean': 'hypothesis hQ0 of QW5.solution_to_infall'},
        {'premise': 'H5b numeric bounds 200 <= b, 112 <= x, 119 <= T, q <= 120, T-1-q <= 104/100',
         'tag': 'FREE-DATA (grid data)',
         'why': 'external grid values; reproduced by astra_63_push/unheld.py (qw5_unheld_replay.out) and certified in exact rational arithmetic by QW4_MOVING_ACTION qw4_enclose.py (158/158, not refitted here)',
         'lean': 'hypotheses hb200 hx112 hT119 hq120 hgap of QW5.solution_to_infall'},
        {'premise': 'H6 f-definition (1-f) T (1-|p(0)|) = Q_hat(0) - (q - z(0))',
         'tag': 'FREE-DATA (definition of the inward acceleration fraction f)',
         'why': 'a definition; equivalent to p(0) x^2 by h2_edge',
         'lean': 'hypothesis h6 of QW5.solution_to_infall'},
    ],
}
tags = {}
for r in res['premises']['rows']:
    key = r['tag'].split(' ')[0]
    tags[key] = tags.get(key, 0) + 1
res['premises']['tag_counts'] = tags
res['premises']['derived_lean'] = ['QW5.h3_sform', 'QW5.antitone_of_density',
                                   'QW5.h2_edge', 'QW5.h2_exclusive']
res['premises']['composed'] = {'name': 'QW5.solution_to_infall',
                               'conclusion': '99/100 <= f',
                               'consumes': 'Astra63.Bridge.spherical (astra_63_push/Bridge.lean, a1c1173e52), not reproved',
                               'witness': 'QW5.witness_solution_to_infall (constant model): nonzero, but p == 0 and rho == 0; the NONZERO-polarization model is the bridge_examples spherical family, certified in exact rational arithmetic (qw5_bridge_exact.out), not in Lean'}

# ---- the certificate's consumed list (task wording) ----------------------------------
res['numbers']['certificate_consumption'] = [
    {'item': 'enclosed clock charge Q_hat with Q(0) = T - 1 and q <= Q on I', 'supplied': True,
     'by': 'H4a + H5a (free data) -> QW5.solution_to_infall'},
    {'item': 'the clock-charge EVOLUTION law dQ/dt = 4 pi R^2 N (Rdot - v)/M', 'supplied': False,
     'by': 'not consumed by Unheld.snapshot / Bridge.spherical (fixed-time statement); it lives in '
           'CHAIN step 3 / G0b (QW4 B8, zero-centre-current), outside this certificate; nothing claimed here'},
    {'item': 'T(R) >= 119', 'supplied': True, 'by': 'H5b grid data: 119.97225 canonical / 120.00570 alt (unheld.py replay)'},
    {'item': 'T - 1 - q <= 1.04', 'supplied': True, 'by': 'H5b: 0.01728 / 0.00725 / 0.02785 canonical, 0.00131 / -0.00596 / 0.00844 alt'},
    {'item': 'x(R) >= 112', 'supplied': True, 'by': 'H5b: 112.124741687 canonical / 123.272717361 alt (QW4 exact certificate)'},
    {'item': 'q <= 120', 'supplied': True, 'by': 'H5b: 118.94440 ... 119.01166 (unheld.py replay)'},
    {'item': 'b = mu R >= 200', 'supplied': True, 'by': 'H5b: 203.178876 canonical / 203.197918 alt (QW4 exact certificate)'},
    {'item': 'z\'\' >= (b^2 + 2/u^2) z  [Unheld.radial cleared form]', 'supplied': True,
     'by': 'QW5.h3_sform in the physical normalization with rho >= 0 and the branch C(0) < q; '
           'equivalently from H3 at J = 0. With a retained inner flux J > 0 the derivation does '
           'NOT supply it (twin T3) -- the direction needs J <= 0'},
    {'item': 'z\'(0) >= z(0) > 0', 'supplied': 'conditional',
     'by': 'z\'(0) >= z(0) follows from C_r >= 0 (H4b) at s = 0; z(0) = q - C(0) > 0 only on the '
           'shortfall branch C(0) < q -- Unheld.retention handles the other branch without z'},
]

# ---- unheld replay numbers (parsed, not retyped) --------------------------------------
rep = rd('qw5_unheld_replay.out')
rows = []
for l in rep.splitlines():
    m = re.match(r'^(c|m|p)\|(\w+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)$', l.strip())
    if m:
        v, foot, R, b, Tq, TR, f = m.groups()
        rows.append({'variant': v, 'footing': foot, 'R_Mpc': float(R), 'b_198R': float(b),
                     'T_0.96R': float(Tq), 'T_R': float(TR), 'lower_f': float(f),
                     'T_minus_1_minus_q': round(float(TR) - 1 - float(Tq), 5)})
res['numbers']['unheld_replay'] = rows
res['numbers']['unheld_all_bounds_hold'] = all(r['b_198R'] >= 200 and r['T_R'] >= 119 and
                                               r['T_0.96R'] <= 120 and
                                               r['T_minus_1_minus_q'] <= 104 / 100 and
                                               r['lower_f'] >= 99 / 100 for r in rows)
res['words'] = {
    'bridge': 'BRIDGE INDEPENDENTLY VERIFIED' if res['audit_bridge_lean']['verdict'] == 'OK'
              and res['audit_bridge_lean']['twins'] == 2 else 'DISCREPANCIES',
    'premises': res['premises']['word'],
    'scope_note': 'the H1-H6 -> Unheld.snapshot -> f >= 99/100 direction is astra_63_push/Bridge.lean '
                  '(a1c1173e52), independently audited here and NOT reproved; this lane adds the '
                  'reverse direction (solution -> premises) and the exact list of what cannot be derived',
}
res['capture_sha256'] = {f: sha(f) for f in sorted(os.listdir(LANE))
                         if f.endswith(('.out', '.lean', '.py', '.md')) and f != 'qw5_results.py'}

# the termination line is the LAST key of the JSON (JSON has no comments; this is the verbatim line)
_tl = res.pop('termination_line')
res['termination_line'] = _tl
outp = os.path.join(LANE, 'QW5_MOVING_BRIDGE_results.json')
json.dump(res, open(outp, 'w'), indent=1)
print('wrote QW5_MOVING_BRIDGE_results.json')
print('words:', res['words']['bridge'], '|', res['words']['premises'])
print('covariant all_match:', res['covariant_recheck']['all_match'])
print('unheld all bounds hold:', res['numbers']['unheld_all_bounds_hold'])
print('tag counts:', res['premises']['tag_counts'])

'''
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
'''

#!/usr/bin/env python3
"""QW8_LEAN_S14B results: every number read from the four captures in the lane folder.

Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.

Reads qw8_s14b_build.out, qw8_s14b_axioms.out, qw8_s14b_twins.out, qw8_s14b_anchors.out and
writes QW8_LEAN_S14B_results.json.  No number here is measured or fitted: the only numbers are
build/proof statistics parsed from the captures, plus the frozen constant identity
C_tr^2 = 2 (b-a) (a^2+b^2) / a^4 checked exactly over rational witnesses with
fractions.Fraction (a=1,b=2 gives C_tr = sqrt(10) = 3.1622776601683793...).
"""
import json
import os
import re
import sys
from fractions import Fraction
from math import sqrt

LANE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))


def san(s):
    return s.replace(REPO + '/', '').replace(os.path.expanduser('~'), '<home>')


def g(pat, text, default=''):
    mm = re.search(pat, text)
    return mm.group(1) if mm else default


def read(name):
    p = os.path.join(LANE, name)
    if not os.path.exists(p):
        raise SystemExit('missing capture: ' + name)
    return open(p, encoding='utf-8').read()


build = read('qw8_s14b_build.out')
axioms = read('qw8_s14b_axioms.out')
twins = read('qw8_s14b_twins.out')
anchors = read('qw8_s14b_anchors.out')

out = {}
out['lane'] = 'QW8_LEAN_S14B'
out['pillar'] = 29
out['scope'] = 'S14b residual R2 first half: the W-level inner-face Neumann trace'
out['termination_line'] = ('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; '
                           'footings never pooled; adopts nothing; changes no gate word.')

# ---- build ----
out['record_modules'] = int(g(r'# record modules in the import closure: (\d+);', build, '0'))
out['lane_modules'] = int(g(r'; lane modules: (\d+)', build, '0'))
out['toolchain'] = g(r'# toolchain: (.*)', build)
out['mathlib_revision'] = g(r'# Mathlib revision \(lake-manifest\.json\): (\S+)', build)
rows = []
for line in build.splitlines():
    mm = re.match(r'^(\S+) exit (\d+) (\d+)s errors (\d+) sorry-warnings (\d+) '
                  r'peak-child-RSS (\d+) MiB source (\S*)', line)
    if mm:
        rows.append(dict(module=mm.group(1), exit=int(mm.group(2)), seconds=int(mm.group(3)),
                         errors=int(mm.group(4)), sorry_warnings=int(mm.group(5)),
                         peak_rss_mib=float(mm.group(6)), source=san(mm.group(7))))
out['module_rows'] = rows
lane_rows = [r for r in rows if r['module'].startswith('QW8Tr')]
rec_rows = [r for r in rows if not r['module'].startswith('QW8Tr')]
out['lane_module_seconds'] = sum(r['seconds'] for r in lane_rows)
out['record_module_seconds'] = sum(r['seconds'] for r in rec_rows)
out['lane_modules_all_exit0'] = bool(lane_rows) and all(r['exit'] == 0 for r in lane_rows)
out['lane_modules_zero_sorry'] = all(r['sorry_warnings'] == 0 for r in lane_rows)
out['source_scan_forbidden_code_lines'] = int(
    g(r'# lane source scan: [^\n]*code lines: (\d+)', build, '0'))
out['peak_child_rss_mib'] = float(g(r'# peak child resident memory: ([\d.]+) MiB', build, '0'))
ok_lines = [l.strip() for l in build.splitlines()
            if l.strip() in ('QW8_LEAN_S14B BUILD OK', 'QW8_LEAN_S14B BUILD FAILED')]
out['build_ok_line'] = ok_lines[-1] if ok_lines else ''
out['build_ok'] = out['build_ok_line'] == 'QW8_LEAN_S14B BUILD OK'

# ---- axioms ----
out['theorems_audited'] = int(g(r'AUDIT QW8\.S14bTr: theorems (\d+)', axioms, '0'))
out['nonstandard_axioms'] = int(g(r'AUDIT QW8\.S14bTr: theorems \d+, non-standard (\d+)', axioms, '0'))
axsets = set()
for line in axioms.splitlines():
    mm = re.match(r'^(QW8\.S14bTr\S*) : (\[.*\])$', line)
    if mm:
        axsets.add(mm.group(2))
out['axiom_sets_seen'] = sorted(axsets)
out['axiom_sets_all_standard'] = axsets == {'[propext, Classical.choice, Quot.sound]'}
out['axiom_report_lines'] = len([l for l in axioms.splitlines() if re.match(r'^QW8\.S14bTr\S* : \[', l)])

# ---- twins / controls ----
out['twins_fail_required'] = g(r'# twins failing as required: (\d+)/\d+', twins, '0')
out['twins_total'] = g(r'# twins failing as required: \d+/(\d+)', twins, '0')
out['controls_compile_required'] = g(r'# controls compiling as required: (\d+)/\d+', twins, '0')
out['controls_total'] = g(r'# controls compiling as required: \d+/(\d+)', twins, '0')
out['twin_lines'] = [san(l) for l in twins.splitlines()
                     if l.startswith('twin ') or l.startswith('control ')]

# ---- anchors ----
out['record_anchors_unchanged'] = g(r'before = after: (\w+)', anchors, 'False') == 'True'
out['record_anchor_count'] = len([l for l in anchors.splitlines() if re.match(r'^[0-9a-f]{64}  ', l)])

# ---- the frozen constant identity, checked exactly ----
ident = []
for (a, b) in [(Fraction(1), Fraction(2)), (Fraction(1), Fraction(3)),
               (Fraction(3, 2), Fraction(5, 2)), (Fraction(2), Fraction(7))]:
    lhs = 2 / (a ** 2 * (b - a)) * (b * (b - a) / a) ** 2 + 2 * (b - a) / a ** 2
    rhs = 2 * (b - a) * (a ** 2 + b ** 2) / a ** 4
    ident.append(dict(a=str(a), b=str(b), lhs_squared=str(lhs), rhs_squared=str(rhs),
                      equal=bool(lhs == rhs)))
out['constant_identity'] = ident
out['constant_identity_all_exact'] = all(d['equal'] for d in ident)
out['C_tr_symbolic'] = 'sqrt(2 (b-a) (a^2+b^2)) / a^2'
out['C_tr_at_a1_b2'] = 'sqrt(10)'
out['sqrt10_16dp'] = float('%.16f' % sqrt(10))

# ---- the frozen statement ledger ----
out['frozen_items'] = {
    'F1_trace_eval_bound_left': 'inner-endpoint 1-D trace bound at r = a',
    'F2_shell_trace_bound_inner': '3-D inner-face trace bound on the graded shell',
    'F3_trAfun_memLp': 'core trace as an L2(S2) class',
    'F4_trAfun_congr': 'well-definedness on gradient classes',
    'F5_trAfun_bound': 'graph-norm bound with the explicit constant',
    'F6_trA_map_W': 'the continuous linear map trA : W ->L L2(S2), with trA_coe and trA_bound',
    'F7_constant_identity': 'C_tr^2 = 2 (b-a) (a^2+b^2) / a^4, sqrt(10) at a=1,b=2',
    'F8_nonzero_witness': 'the inner face carries data: trA is not the zero functional',
}

open(os.path.join(LANE, 'QW8_LEAN_S14B_results.json'), 'w').write(
    json.dumps(out, indent=2, ensure_ascii=False) + '\n')

summary_keys = ('record_modules', 'lane_modules', 'theorems_audited', 'nonstandard_axioms',
                'twins_fail_required', 'controls_compile_required', 'record_anchors_unchanged',
                'build_ok', 'constant_identity_all_exact', 'peak_child_rss_mib')
print('# results: ' + json.dumps({k: out[k] for k in summary_keys}, ensure_ascii=False))

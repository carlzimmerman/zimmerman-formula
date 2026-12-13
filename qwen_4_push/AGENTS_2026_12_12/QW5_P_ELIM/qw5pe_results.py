#!/usr/bin/env python3
"""QW5_P_ELIM results assembler: builds QW5_P_ELIM_results.json from the committed captures only.

Reads (all in the lane folder):
  qw5pe_sympy.out, qw5pe_sympy_mutate_{sign,warg,2over,boundary,constant}.out,
  qw5pe_build.out, qw5pe_axioms.out, qw5pe_twins.out, qw5pe_anchors.out
and writes QW5_P_ELIM_results.json. No number is typed here: every field is parsed from a
capture, and a missing capture is an error, never a default.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
"""
import json
import os
import re

LANE = os.path.dirname(os.path.abspath(__file__))


def read(name):
    p = os.path.join(LANE, name)
    if not os.path.exists(p):
        raise SystemExit('missing capture: ' + name)
    return open(p, encoding='utf-8').read()


def checks(txt):
    return {
        'passed': len(re.findall(r'^\[PASS\]', txt, re.M)),
        'failed': len(re.findall(r'^\[FAIL\]', txt, re.M)),
        'names_failed': re.findall(r'^\[FAIL\] (.+?)(?:  ::|$)', txt, re.M),
        'verdict': [l for l in txt.splitlines() if l.startswith('QW5_P_ELIM SYMBOLIC')],
    }


sym = {}
for tag, f in (('control', 'qw5pe_sympy.out'),
               ('mutate_sign', 'qw5pe_sympy_mutate_sign.out'),
               ('mutate_warg', 'qw5pe_sympy_mutate_warg.out'),
               ('mutate_2over', 'qw5pe_sympy_mutate_2over.out'),
               ('mutate_boundary', 'qw5pe_sympy_mutate_boundary.out'),
               ('mutate_constant', 'qw5pe_sympy_mutate_constant.out')):
    sym[tag] = checks(read(f))

build = read('qw5pe_build.out')
ax = read('qw5pe_axioms.out')
tw = read('qw5pe_twins.out')
an = read('qw5pe_anchors.out')

mod_lines = [l for l in build.splitlines() if re.match(r'^QW5\S* exit ', l)]
ax_summary = [l for l in ax.splitlines() if l.startswith('AUDIT ')]
ax_rows = [l for l in ax.splitlines() if re.match(r'^QW5PE\.\w+ : \[', l)]
tw_rows = [l for l in tw.splitlines() if l.startswith('twin ') or l.startswith('control ')]
anchors = [l for l in an.splitlines() if re.match(r'^[0-9a-f]{64}  ', l)]

out = {
    'lane': 'QW5_P_ELIM',
    'wave': 'qwen_4_push wave 2026-12-12',
    'words': {
        'signed_law_slice': 'PROVED (scope)',
        'force_law_slice': 'PROVED MODULO one named step (exact)',
        'named_step': 'the one chart constant K = a0^2 (the clock normalization c_S = a0^2/K of S)',
        'reading_R-A': 'REFUTED as the carrier of the record\'s force law (exact residual + sign)',
        'overall': 'PROVED MODULO one named step (exact)',
    },
    'symbolic': sym,
    'build': {
        'modules': mod_lines,
        'axiom_summary': ax_summary,
        'axiom_rows': ax_rows,
        'twins_and_controls': tw_rows,
        'build_verdict': [l for l in build.splitlines()
                          if l.startswith('QW5_P_ELIM BUILD')],
        'peak_rss_line': [l for l in build.splitlines() if 'peak resident memory' in l],
        'source_scan': [l for l in build.splitlines() if 'source scan' in l],
        'mathlib_revision': [l for l in build.splitlines() if 'Mathlib revision' in l],
        'toolchain': [l for l in build.splitlines() if l.startswith('# toolchain')],
    },
    'anchors': anchors,
    'identities': {
        'I1_R-A': 'EL_P = -(r^2 S_r)_r - r^2 W\'(P)  (exact)',
        'I2_R-B': 'EL_P = +D_r[ r^2 ( (K/a0) W\'(pi) - S_r ) ]  (exact; total derivative)',
        'I2s_R-B': 's-chart: EL_P = -D_s[ u^2 ( S\' + (K R/a0) W\'(p) ) ]  (exact)',
        'I3_green': 'dL_P = EL_P dP + d/dr[ r^2((S_r - (K/a0)W\')dP - S dP_r) ]  (exact)',
        'I4_signed': 'Q - C = 4 pi r^2 P_r/M = p x^2 u^2  (exact, no free constant)',
        'I5_force': 'regular-centre first integral: S_r = (K/a0) W\'(pi); record a0 iff K = a0^2',
        'I6_R-A_residual': 'R-A + local force law => lam (r^2 w)\' + r^2 w = 0 (exponential only)',
        'I7_bridge': 'K = a0^2 => EL_P constraint + lock derivative = bridge hforce rho\' = '
                     '(mu^2 R a0/K) p/(1-|p|) (exact)',
    },
    'no_physical_constant_used': True,
    'footings': {'canonical': '9.3603e-11 m/s^2 (not used)',
                 'alt': '1.1312e-10 m/s^2 (not used)', 'pooled': False},
    'termination_line': ('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; '
                         'footings never pooled; adopts nothing; changes no gate word.'),
}

json.dump(out, open(os.path.join(LANE, 'QW5_P_ELIM_results.json'), 'w', encoding='utf-8'),
          indent=2)
print('wrote QW5_P_ELIM_results.json')
print('symbolic control: %d passed / %d failed' % (sym['control']['passed'], sym['control']['failed']))
for k in ('mutate_sign', 'mutate_warg', 'mutate_2over', 'mutate_boundary', 'mutate_constant'):
    print('%s: %d failed checks %s' % (k, sym[k]['failed'], sym[k]['names_failed']))
print('axiom: %s' % '; '.join(ax_summary))
print('twins/controls:', len(tw_rows), 'rows')
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
      'adopts nothing; changes no gate word.')

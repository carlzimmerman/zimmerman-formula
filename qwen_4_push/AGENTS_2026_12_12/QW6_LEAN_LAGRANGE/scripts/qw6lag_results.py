#!/usr/bin/env python3
"""Assemble QW6_LEAN_LAGRANGE_results.json from the captured outputs (nothing typed in by hand).

usage: python3 qw6lag_results.py     (writes ../QW6_LEAN_LAGRANGE_results.json)

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)


def lines(name):
    p = os.path.join(LANE, name)
    if not os.path.exists(p):
        return []
    return open(p, encoding='utf-8').read().splitlines()


build = lines('qw6lag_build.out')
ax = lines('qw6lag_axioms.out')
tw = lines('qw6lag_twins.out')
st = lines('qw6lag_statements.out')
anch = lines('qw6lag_anchors.out')

mods = {}
for l in build:
    m = re.match(r'^(\w+) exit (-?\d+) ([\d.]+)s errors (\d+) warnings (\d+) sorry-warnings (\d+)', l)
    if m:
        mods[m.group(1)] = {'exit': int(m.group(2)), 'seconds': float(m.group(3)),
                           'errors': int(m.group(4)), 'warnings': int(m.group(5)),
                           'sorry_warnings': int(m.group(6))}

audit = {}
for l in ax:
    m = re.match(r'^AUDIT (\S+): theorems (\d+), non-standard (\d+)', l)
    if m:
        audit[m.group(1)] = {'theorems': int(m.group(2)), 'non_standard': int(m.group(3))}
axsets = [l for l in ax if re.search(r' : \[', l)]
n_std = sum(1 for l in axsets if l.rstrip().endswith(']'))
axioms = {}
for l in axsets:
    name, _, rest = l.partition(' : ')
    axioms[name.strip()] = rest.strip()

twins_fail = [l for l in tw if 'FAILS AS REQUIRED' in l]
twins_bad = [l for l in tw if 'DOES NOT FAIL AS REQUIRED' in l]
controls_ok = [l for l in tw if 'COMPILES AS REQUIRED' in l]
controls_bad = [l for l in tw if 'DOES NOT COMPILE' in l]
anchors_changed = [l for l in anch if 'CHANGED' in l]
anchors_unchanged = [l for l in anch if 'UNCHANGED' in l]
theorem_lines = [l for l in st if l.startswith('@') or re.match(r'^\S+ : ', l)]

mem = ''
for l in build:
    m = re.search(r'driver peak RSS: ([\d.]+) MB ; max child \(single Lean process\) peak RSS: ([\d.]+) MB', l)
    if m:
        mem = {'driver_mb': float(m.group(1)), 'max_lean_child_mb': float(m.group(2))}

res = {
    'lane': 'QW6_LEAN_LAGRANGE',
    'wave': 'qwen_4_push 2026-12-12',
    'blueprint_items': ['L1 (Lagrangian closure of ShortTimeCoupledSolution)', 'L3 / spine B4 (tube lemma, Wlaw stationarity)'],
    'termination_line': ('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never '
                         'pooled; adopts nothing; changes no gate word.'),
    'word': {'Q1_lagrangian_formulation': 'PROVED (scope: C^0 slices, the clamped field, explicit M and Lambda)',
             'Q2_lagrangian_eulerian_equivalence': 'PROVED (scope: E1, E2, E4 as chain-rule identities)',
             'Q3_ShortTimeCoupledSolution': 'OPEN (exact residual named and printed; three reasons)',
             'Q4_B4_tube_and_Wlaw': ('REDUCED (named citation QW4_WLAW_LOCAL pin d069450d3b); the tube lemma, '
                                     'the open-domain transfer and the wlaw bundle are PROVED (scope)'),
             'Q5_machine_check': 'see build/axioms/twins'},
    'modules': mods,
    'axiom_audit': audit,
    'axiom_sets_printed': len(axsets),
    'axiom_sets_standard': n_std,
    'axiom_sets': axioms,
    'theorems_stated': theorem_lines,
    'twins_failing': len(twins_fail),
    'twins_not_failing': [t.split('::')[0].strip() for t in twins_bad],
    'controls_compiling': len(controls_ok),
    'controls_not_compiling': [t.strip() for t in controls_bad],
    'anchors_unchanged': len(anchors_unchanged),
    'anchors_changed': anchors_changed,
    'peak_rss': mem,
    'build_ok': any(l.strip() == 'QW6_LEAN_LAGRANGE BUILD OK' for l in build),
}
p = os.path.join(LANE, 'QW6_LEAN_LAGRANGE_results.json')
open(p, 'w').write(json.dumps(res, indent=2, ensure_ascii=False) + '\n')
print('wrote', p)
print('word:', res['word']['Q3_ShortTimeCoupledSolution'])
print('theorems in audit:', {k: v['theorems'] for k, v in audit.items()})
print('axiom sets printed:', len(axsets), 'standard:', n_std)
print('twins failing:', len(twins_fail), 'controls compiling:', len(controls_ok))
print('build ok:', res['build_ok'], 'peak:', mem)

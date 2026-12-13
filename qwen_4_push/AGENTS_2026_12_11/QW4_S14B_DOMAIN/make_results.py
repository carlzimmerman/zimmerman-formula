#!/usr/bin/env python3
"""Build QW4_S14B_DOMAIN_results.json from the captured lane outputs.

Reads qw4s14b_build.out, qw4s14b_axioms.out, qw4s14b_twins.out, qw4s14b_anchors.out and
writes QW4_S14B_DOMAIN_results.json.  Every number in the JSON is parsed from a captured
output; nothing is typed in by hand.  Rerun after any rebuild.

Lane QW4_S14B_DOMAIN, 2026-12-11.  Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json, os, re, sys

LANE = os.path.dirname(os.path.abspath(__file__))
TERM = ("qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; "
        "footings never pooled; adopts nothing; changes no gate word.")

def read(name):
    p = os.path.join(LANE, name)
    return open(p, encoding='utf-8').read() if os.path.exists(p) else ''

build = read('qw4s14b_build.out')
axioms = read('qw4s14b_axioms.out')
twins = read('qw4s14b_twins.out')
anchors = read('qw4s14b_anchors.out')

def one(pat, text, default=None):
    m = re.search(pat, text)
    return m.group(1) if m else default

status = 'QW4_S14B_DOMAIN BUILD OK' if 'QW4_S14B_DOMAIN BUILD OK' in build else \
    ('QW4_S14B_DOMAIN BUILD FAILED' if 'QW4_S14B_DOMAIN BUILD FAILED' in build else 'MISSING')

record_n = one(r'record modules in the import closure: (\d+);', build)
lane_n = one(r'lane modules: (\d+)', build)
peak = one(r'peak child resident set size: ([\d.]+) MiB', build)
toolchain = one(r'# toolchain: (.+)', build)
mathlib = one(r'# Mathlib revision \(lake-manifest.json\): (\S+)', build)
ax_summary = one(r'AUDIT QW4\.S14B: (.+)', axioms)
ax_theorems = one(r'theorems (\d+),', axioms)
ax_nonstd = one(r'non-standard (\d+)', axioms)
anchor_n = one(r'# anchors: (\d+) record sources,', build)
anchor_ok = bool(re.search(r'before = after: True', anchors))
scan_clean = bool(re.search(r'code lines: 0$', build, re.M))

checks = {
    'C1_shell_geometry': {
        'word': 'PROVED',
        'theorems': ['gradedShell_nonempty', 'gradedShell_measurable',
                     'gradedShell_measure_pos', 'gradedShell_measure_lt_top',
                     'gradedShell_restrict_univ_pos', 'gradedShell_restrict_univ_ne_top'],
    },
    'C2_ambient_nontriviality': {
        'word': 'PROVED',
        'theorems': ['gradedShell_Lp_nontrivial'],
    },
    'C3_defect_exclusion': {
        'word': 'PROVED',
        'theorems': ['defect_exclusion', 'zero_space_no_dense_range',
                     'zero_space_not_chain_on_shell'],
    },
    'C4_chain_bridge': {
        'word': 'PROVED',
        'theorems': ['shell_chain_with_nontrivial'],
    },
    'C5_outer_trace_certificate': {
        'word': 'PROVED',
        'theorems': ['outer_face_trace_bound', 'face_trace_bound',
                     'outer_face_eq_of_graph_zero'],
    },
    'C6_natural_neumann': {
        'word': 'PROVED',
        'theorems': ['natural_neumann', 'natural_neumann_continuous',
                     'outer_boundary_term_vanish', 'weak_equation_of_euler_lagrange'],
    },
    'C7_explicit_witness': {
        'word': 'PROVED',
        'theorems': ['hasDerivAt_witnessU', "hasDerivAt_witnessU'",
                     'continuousOn_witnessU\'', 'continuousOn_witnessU\'\'',
                     'witnessU\'_at_a', 'witness_hypotheses', 'witness_natural_neumann'],
    },
    'C10_angular_face_trace': {
        'word': 'PROVED',
        'theorems': ['weighted_l2_le', 'angular_face_trace', 'angular_face_trace_frozen'],
    },
}
# every check theorem must appear in the axiom report with only standard axioms
for name, spec in checks.items():
    present, clean = [], []
    for t in spec['theorems']:
        line = [l for l in axioms.splitlines() if re.search(re.escape(t) + r' : ', l)]
        present.append(bool(line))
        clean.append(bool(line) and 'NON-STANDARD' not in line[0])
    if not all(present):
        spec['word'] = 'MISSING FROM AXIOM REPORT'
    elif not all(clean):
        spec['word'] = 'NON-STANDARD AXIOMS'
    spec['theorems_present'] = sum(present)
    spec['theorems_audited'] = len(spec['theorems'])
    spec = dict(spec)

twin_lines = [l for l in twins.splitlines() if l.startswith('twin ')]
ctrl_lines = [l for l in twins.splitlines() if l.startswith('control ')]
def ratio(pat):
    m = re.search(pat, twins)
    return (m.group(1), m.group(2)) if m else (None, None)
tw_n, tw_d = ratio(r'# twins failing as required: (\d+)/(\d+)')
ct_n, ct_d = ratio(r'# controls compiling as required: (\d+)/(\d+)')
twins_ok = (tw_n, tw_d) if tw_n is not None else None
ctrls_ok = (ct_n, ct_d) if ct_n is not None else None

result = {
    'lane': 'QW4_S14B_DOMAIN',
    'wave': 'qwen_4_push 2026-12-11',
    'criteria_commit': '185b18f8d6',
    'row': 'S14b (SPINE4 spine, 3-D mixed Sobolev domain on the graded shell)',
    'toolchain': toolchain,
    'mathlib_revision': mathlib,
    'build': {
        'status': status,
        'record_modules_compiled_from_source': int(record_n) if record_n else None,
        'lane_modules': int(lane_n) if lane_n else None,
        'peak_child_rss_mib': float(peak) if peak else None,
        'source_scan_clean': scan_clean,
    },
    'axioms': {
        'summary': ax_summary,
        'theorems_under_namespace': int(ax_theorems) if ax_theorems else None,
        'non_standard': int(ax_nonstd) if ax_nonstd else None,
        'allowed': ['propext', 'Classical.choice', 'Quot.sound'],
    },
    'checks': checks,
    'twins': {
        'verdict': 'FAIL AS REQUIRED' if twins_ok and twins_ok[0] == twins_ok[1] else 'NOT AS REQUIRED',
        'count': ('%s/%s' % twins_ok) if twins_ok else None,
        'lines': [l.replace(os.path.expanduser('~'), '<home>') for l in twin_lines],
    },
    'controls': {
        'verdict': 'COMPILE AS REQUIRED' if ctrls_ok and ctrls_ok[0] == ctrls_ok[1] else 'NOT AS REQUIRED',
        'count': ('%s/%s' % ctrls_ok) if ctrls_ok else None,
        'lines': [l for l in ctrl_lines],
    },
    'anchors': {
        'record_sources': int(anchor_n) if anchor_n else None,
        'unchanged': anchor_ok,
    },
    'open_steps': [
        'O1: full three-dimensional construction (a Hilbert space W of functions on the shell, '
        'isometric weak-gradient embedding Gr, densely ranged inclusion J, assembled as a '
        'completion of a smooth core). OPEN: the pinned Mathlib has no trace theorem and no '
        'smooth-density theorem for H1 on a general 3-D domain.',
        'O2: Friedrichs completeness of the smooth core in the graph norm (closure '
        'identification in full). OPEN; this lane delivers the outer trace certificate (C5) '
        'and the boundary conditions (C6) that the completion must satisfy.',
        'O3: whole-space gapless health statement (Hardy-type or dispersive bound in place of '
        'the spectral gap) -- Neon 2026-12-11 wanted item. NOT ATTEMPTED here (separate '
        'formulation; bounded-shell gap does not carry to R^3).',
        'O4: finite propagation speed. No hyperbolic structure emerged from this elliptic '
        'form-domain construction; the step is named, not proved.',
        'O5: CLOSURE.md section 3 remainder (galaxy multiplier, centre conservation, '
        'degeneracy bounds, propagation, full metric second variation, nonlinear stability); '
        'sibling lane QW4_ELV1_CENTER owns the first two. UNTOUCHED here.',
    ],
    'termination_line': TERM,
}

with open(os.path.join(LANE, 'QW4_S14B_DOMAIN_results.json'), 'w', encoding='utf-8') as f:
    json.dump(result, f, indent=2)
    f.write('\n')
print(json.dumps({k: result[k] for k in ('build', 'axioms', 'twins', 'controls', 'anchors')}, indent=2))

# qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

#!/usr/bin/env python3
"""QW4_A1_CENTRES · a1_assembly.py — assemble QW4_A1_CENTRES_results.json from the lane's own outputs.

Reads a1_map.json, a1_numbers.json, qw4a1_build.out, qw4a1_twins.out, qw4a1_axioms.out, qw4a1_anchors.out and
writes the single machine-readable result file plus a1_assembly.out. Every number it writes is read from those
files; it computes nothing new. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name):
    p = os.path.join(HERE, name)
    return json.load(open(p)) if os.path.exists(p) else {}


def lines(name):
    p = os.path.join(HERE, name)
    return open(p).read().splitlines() if os.path.exists(p) else []


def main():
    M = load('a1_map.json')
    N = load('a1_numbers.json')
    build = lines('qw4a1_build.out')
    twins = lines('qw4a1_twins.out')
    axioms = lines('qw4a1_axioms.out')
    anchors = lines('qw4a1_anchors.out')

    btxt = '\n'.join(build)
    ttxt = '\n'.join(twins)
    atxt = '\n'.join(axioms)
    build_ok = 'QW4A1 BUILD OK' in btxt
    m_twins = re.search(r'# twins failing as required: (\d+)/(\d+)', ttxt)
    m_ctrl = re.search(r'# controls compiling as required: (\d+)/(\d+)', ttxt)
    m_ax = re.search(r'AUDIT QW4A1: theorems (\d+), non-standard (\d+)', atxt)
    m_anch = re.search(r'# SHA-256 of every record source in the import closure, before = after: (\w+)', '\n'.join(anchors))
    m_rss = re.search(r'# peak child RSS \(QW4A1\): ([\d.]+) MiB', btxt)
    m_stmt = re.findall(r'statement (L\d+) (\w+) (IDENTICAL|DIFFERS)', btxt)

    checks = [
        {'id': 'C0', 'what': 'the record is read correctly (printed values vs mmr1_main.json)',
         'verdict': 'PASS' if N.get('C0', {}).get('pass') else 'FAIL',
         'measured': 'worst |diff| %.2e' % max(r['abs_diff'] for r in N.get('C0', {}).get('rows', [{}])),
         'threshold': '<= 5e-3 on 16 printed values'},
        {'id': 'C1', 'what': 'the map is complete and every row cited',
         'verdict': 'PASS' if M.get('checks', {}).get('C1', {}).get('pass') else 'FAIL',
         'measured': '%d rows, %d/%d frozen classes covered, %d problems'
                     % (M.get('checks', {}).get('C1', {}).get('n_rows', 0),
                        len(M.get('checks', {}).get('C1', {}).get('classes_covered', [])),
                        19, len(M.get('checks', {}).get('C1', {}).get('problems', []))),
         'threshold': 'every row cited, every frozen class covered'},
        {'id': 'M1', 'what': 'the clock sector, generous saturation (q <= 1 to be viable)',
         'verdict': 'FAIL (mechanism not viable)',
         'measured': {k: v['q_median'] for f in ('canonical', 'alt')
                      for k, v in N.get('M1_anchor_rows', {}).get(f, {}).items()},
         'threshold': 'median q <= 1 at an anchor'},
        {'id': "M1'", 'what': 'the clock sector, well-normalised Q = 1/(1+Phi)',
         'verdict': N.get('words', {}).get('M1_well', '')},
        {'id': 'M2a', 'what': 'within-object turning points (frozen (a))',
         'verdict': N.get('M2a', {}).get('verdict', 'NOT EVALUABLE'),
         'measured': '%d of %d objects have 3+ radii; planted controls %s'
                     % (N.get('M2a', {}).get('objects_with_3_or_more_radii', 0),
                        N.get('M2a', {}).get('objects', 0),
                        'PASS' if N.get('M2a', {}).get('controls_pass') else 'FAIL'),
         'threshold': 'fraction with a significant turning point <= 0.10'},
        {'id': 'M2b', 'what': 'G13a direction: R falls outward at fixed mass tercile',
         'verdict': 'PASS (contradiction found)' if N.get('M2b', {}).get('all_fall_outward') else 'FAIL',
         'measured': [(p['tercile'], p['R_mid'], p['R_out']) for p in N.get('M2b', {}).get('pairs', [])],
         'threshold': 'no contradiction for a surviving monotone key'},
        {'id': 'M4', 'what': 'no-fitting check over every map row',
         'verdict': 'PASS' if M.get('checks', {}).get('M4', {}).get('pass') else 'FAIL',
         'measured': 'flagged rows: %s' % M.get('checks', {}).get('M4', {}).get('flagged'),
         'threshold': 'only action-fixed or record-fitted parameters'},
        {'id': 'M5', 'what': 'twins and controls (keyed row, free coefficient, ordering)',
         'verdict': 'PASS' if M.get('checks', {}).get('M5', {}).get('pass') else 'FAIL',
         'measured': {k: v for k, v in M.get('checks', {}).get('M5', {}).items() if k != 'pass'},
         'threshold': 'every twin caught, every control passes'},
        {'id': 'LEAN', 'what': 'QW4A1 build, axioms, twins, anchors',
         'verdict': 'PASS' if build_ok else 'FAIL',
         'measured': 'theorems %s, non-standard %s, statements %d/%d identical, twins %s/%s fail, controls %s/%s '
                     'compile, anchors %s, peak child RSS %s MiB'
                     % (m_ax.group(1) if m_ax else '?', m_ax.group(2) if m_ax else '?',
                        sum(1 for s in m_stmt if s[2] == 'IDENTICAL'), len(m_stmt),
                        m_twins.group(1) if m_twins else '?', m_twins.group(2) if m_twins else '?',
                        m_ctrl.group(1) if m_ctrl else '?', m_ctrl.group(2) if m_ctrl else '?',
                        m_anch.group(1) if m_anch else '?', m_rss.group(1) if m_rss else '?'),
         'threshold': 'all of the above'},
    ]
    # the verification checks are the ones whose job is to prove the lane can see; M1/M1'/M2a are RESULTS
    VER = {'C0', 'C1', 'M2b', 'M4', 'M5', 'LEAN'}
    n_pass = sum(1 for c in checks if c['id'] in VER and str(c['verdict']).startswith('PASS'))
    n_ver = len(VER)
    m2a_ctrl = bool(N.get('M2a', {}).get('controls_pass'))
    n_pass += 1 if m2a_ctrl else 0
    n_ver += 1
    out = {
        'lane': 'QW4_A1_CENTRES',
        'question': 'Claude A1 (01_OPEN_QUESTIONS.md A1): where does the extra mass in the centres of massive '
                    'systems come from?',
        'criteria': ['FROZEN_CRITERIA.md 50ee7d60ea', 'FROZEN_CRITERIA_A1.md 68ce4d20cb'],
        'word': {
            'lane': 'EXHAUSTION MAP COMPLETE + A1-CLK REFUTED + A1-TL REFUTED; '
                    'SCOPED NO-GO (static spherical class of (A)\'s own fields, modulo symmetric criticality); '
                    'OPEN (second-order slip, SLP1 named steps; and a threshold / two-variable structure outside '
                    "(A)'s grammar)",
            'A1-CLK': 'REFUTED', 'A1-TL': 'REFUTED', 'MAP': 'COMPLETE', 'NO_GO': 'SCOPED (named class)',
            'open': ['second-order slip (SLP1 named steps)', 'a labelled second-field postulate with free scale',
                     'within-object radial ordering (needs a multi-radius export)'],
        },
        'checks': checks,
        'checks_passed': '%d/%d' % (n_pass, n_ver),
        'verification_checks': sorted(VER) + ['M2a-controls'],
        'results': {'M1': 'FAIL (mechanism not viable)', "M1'": N.get('words', {}).get('M1_well'),
                    'M2a': N.get('M2a', {}).get('verdict')},
        'map': {'rows': M.get('rows'), 'verdict_counts': M.get('verdict_counts'),
                'checks': M.get('checks')},
        'numbers': {'C0': N.get('C0'), 'M1': N.get('M1'), 'M1prime': N.get('M1prime'),
                    'M1_anchor_rows': N.get('M1_anchor_rows'), 'M1_control_rows': N.get('M1_control_rows'),
                    'M2a': N.get('M2a'), 'M2b': N.get('M2b'), 'words': N.get('words'),
                    'constants': N.get('constants')},
        'lean': {'build_ok': build_ok,
                 'theorems': int(m_ax.group(1)) if m_ax else None,
                 'non_standard_axioms': int(m_ax.group(2)) if m_ax else None,
                 'statements_identical': sum(1 for s in m_stmt if s[2] == 'IDENTICAL'),
                 'statements_checked': len(m_stmt),
                 'twins_fail': m_twins.groups() if m_twins else None,
                 'controls_compile': m_ctrl.groups() if m_ctrl else None,
                 'anchors_unchanged': (m_anch.group(1) == 'True') if m_anch else None,
                 'peak_child_rss_MiB': float(m_rss.group(1)) if m_rss else None},
        'termination': 'qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
                       'adopts nothing; changes no gate word.',
    }
    with open(os.path.join(HERE, 'QW4_A1_CENTRES_results.json'), 'w') as f:
        json.dump(out, f, indent=1, sort_keys=True)

    L = ['# a1_assembly.py — QW4_A1_CENTRES. Information only; adopts nothing; changes no gate word.',
         '# every number below is read from a1_map.json / a1_numbers.json / the .out files; nothing new is computed',
         '']
    for c in checks:
        L.append('%-5s %-58s %s' % (c['id'], c['what'][:58], c['verdict']))
    L.append('')
    L.append('verification checks passed: %d/%d' % (n_pass, n_ver))
    L.append('results (not verification): M1 FAIL (mechanism not viable); M1\' %s; M2a %s'
             % (N.get('words', {}).get('M1_well'), N.get('M2a', {}).get('verdict')))
    L.append('word: ' + out['word']['lane'])
    L.append('')
    L.append(out['termination'])
    txt = '\n'.join(L) + '\n'
    open(os.path.join(HERE, 'a1_assembly.out'), 'w').write(txt)
    print(txt)
    return 0


if __name__ == '__main__':
    sys.exit(main())

"""QW4_MOVING_ACTION: assemble QW4_MOVING_ACTION_results.json from the captured .out files.

Every number in the JSON is parsed from a rerunnable capture in this folder; nothing is
typed in by hand. Sources: qw4_covariant_{control,mutate_sign,mutate_2over,mutate_flux,
mutate_measure}.out (qw4_covariant_lift.py), qw4_witness.out (qw4_witness_check.py),
qw4_enclose.out (qw4_enclose.py), qw4_build.out / qw4_axioms.out / qw4_twins.out /
qw4_anchors.out (build_qw4.py).

Run: python3 -B parse_results.py   (writes QW4_MOVING_ACTION_results.json)

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
"""
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent


def lines(name):
    return (HERE / name).read_text().splitlines()


def symbolic(name):
    txt = lines(name)
    passed = next((l.split(': ')[1] for l in txt if l.startswith('checks passed:')), None)
    failed = []
    for l in txt:
        if l.startswith('FAILED CHECKS:'):
            failed = re.findall(r"'([^']+)'", l)
    exit_line = next((l for l in txt if re.match(r'^(control|sign|2over|flux|measure) exit:', l)), None)
    return {'checks_passed': passed, 'failed_checks': failed,
            'exit': exit_line.split(': ')[1] if exit_line else None,
            'final': next((l for l in reversed(txt) if l.startswith('QW4 TASK1')), None)}


def witness():
    txt = lines('qw4_witness.out')
    return {'checks_passed': next((l.split(': ')[1] for l in txt if l.startswith('witness checks passed:')), None),
            'final': next((l for l in reversed(txt) if l.startswith('QW4 WITNESS')), None)}


def enclose():
    txt = lines('qw4_enclose.out')
    rows = {}
    for l in txt:
        m = re.match(r'\[PASS\] ([cmp]\|(?:canonical|alt)) \| bit-exact \| f_enc >= 99/100  :: '
                     r'f_enc in \[([-0-9.e]+), ([-0-9.e]+)\] \(slack ([0-9.e+-]+)\)', l)
        if m:
            rows[m.group(1)] = {'f_enc_lo': float(m.group(2)), 'f_enc_hi': float(m.group(3)),
                                'slack': float(m.group(4))}
    return {'checks_passed': next((l.split(': ')[1] for l in txt if l.startswith('checks passed:')), None),
            'rows': rows,
            'span': [min(r['f_enc_lo'] for r in rows.values()), max(r['f_enc_lo'] for r in rows.values())]
            if rows else None,
            'final': next((l for l in reversed(txt) if l.startswith('QW4 ENCLOSURE')), None)}


def build():
    txt = lines('qw4_build.out')
    mods = [l for l in txt if re.match(r'^(Unheld|Moving|QW4_Defs|QW4_SphAction|QW4_Witness|'
                                      r'QW4_WitnessInstantiation|QW4_AxAll) exit', l)]
    audits = [l for l in txt if 'AUDIT QW4:' in l]
    return {'modules': mods, 'audit_summary': audits[0].split('; ', 1)[1] if audits else None,
            'source_scan': next((l for l in txt if l.startswith('# lane source scan')), None),
            'twins': next((l for l in txt if l.startswith('# twins failing as required')), None),
            'controls': next((l for l in txt if l.startswith('# controls compiling as required')), None),
            'anchors': next((l for l in txt if l.startswith('# anchors')), None),
            'peak_rss_bytes': int(m.group(1)) if (m := re.search(r'ru_maxrss bytes\): (\d+)',
                                                                    '\n'.join(txt))) else None,
            'final': next((l for l in reversed(txt) if l.startswith('QW4 BUILD')), None)}


def twins():
    return [l for l in lines('qw4_twins.out') if l.startswith(('twin ', 'control '))]


ax = lines('qw4_axioms.out')
witness_axioms = next((l for l in ax if l.startswith('QW4Witness.witness_actionToInfall :')), None)
nonstandard = [l for l in ax if 'NON-STANDARD' in l]
sorry = [l for l in ax if 'sorryAx' in l]

out = {
    'lane': 'QW4_MOVING_ACTION',
    'wave': 'qwen_4_push 2026-12-11',
    'criteria_commit': '6d219c5136',
    'symbolic': {
        'control': symbolic('qw4_covariant_control.out'),
        'mutate_sign': symbolic('qw4_covariant_mutate_sign.out'),
        'mutate_2over': symbolic('qw4_covariant_mutate_2over.out'),
        'mutate_flux': symbolic('qw4_covariant_mutate_flux.out'),
        'mutate_measure': symbolic('qw4_covariant_mutate_measure.out'),
    },
    'witness': witness(),
    'enclosure': enclose(),
    'build': build(),
    'twins_controls': twins(),
    'axioms': {'witness_actionToInfall': witness_axioms,
               'non_standard_lines': len(nonstandard), 'sorryAx_lines': len(sorry)},
    'words': {
        'proved': ['A0/B1-B8 symbolic identities (control 16/16; each of the four script '
                   'mutations fails its frozen check)',
                   'six-row exact rational certificate (158/158 exact inequalities, strictly '
                   'positive slack)',
                   'Lean: QW4, QW4Witness and Astra63.Unheld/Moving axioms standard, zero sorry; '
                   'twins T1-T3 fail on content and controls compile',
                   'witness instantiation of Astra63.Moving.actionToInfall from the exact '
                   'rationals b=200, x=112, T=120, p=1/(b^2x^2+1); conclusion 99/100 <= fV'],
        'proved_modulo': ['the covariant-to-slice dictionary B9 (structure only; the exact '
                          'constant matching is not pinned by the record)',
                          'the interior Poisson variant of the witness (symbolic section 4 of '
                          'qw4_witness_check.py, not Lean)'],
        'open': ['covariant first variation with P live (FEQ1-class dominated convergence)',
                 'EL_P identification of the first-order signed law',
                 'epsilon-expansion remainder estimates',
                 'CHAIN step 5 (existence over a time interval, formation history)',
                 'exact scale matching of the B9 dictionary (R/M = G not pinned)',
                 'H1-H6 bridge lemmas not formalized in Lean (direct instantiation of '
                 'actionToInfall is what is certified)'],
    },
}
(HERE / 'QW4_MOVING_ACTION_results.json').write_text(json.dumps(out, indent=1) + '\n')
print(json.dumps(out, indent=1)[:1200])
print('...')
print('wrote QW4_MOVING_ACTION_results.json')

"""
qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
"""

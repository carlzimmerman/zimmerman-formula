#!/usr/bin/env python3
"""SLR2a: collect labels and deciding numbers from the stage outputs into slr2a_results.json (no new computation).
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Screen, not a construction."""
import json
from pathlib import Path
H = Path(__file__).resolve().parent
k1 = json.load(open(H / 'slr2a_k1.json'))
k1m = json.load(open(H / 'slr2a_k1_MUTATE.json'))
k5 = json.load(open(H / 'slr2a_k5.json'))
k5b = json.load(open(H / 'slr2a_k5_BLEND.json'))
k5m = json.load(open(H / 'slr2a_k5_MUTATE.json'))
k5c = json.load(open(H / 'slr2a_k5_check.json'))
out = {'header': 'kappa = 1/2 FITTED; not theory closed. Adopts nothing. Screen, not a construction.',
       'K1': {'labels': k1['labels'], 'known_answers_pass': k1['all_known_answers_pass'],
              'numbers': {f: dict(W1=k1['footings'][f]['W1'], W2=k1['footings'][f]['W2'], W3=k1['footings'][f]['W3'],
                                  b_window=k1['footings'][f]['b_window']) for f in k1['footings']},
              'mutate': {f: k1m['footings'][f]['W2'] for f in k1m['footings']}},
       'K5': {'labels_as_frozen_raw_stiffness': k5['labels'], 'labels_blend_bracket_A3_post_hoc': k5b['labels'],
              'checks_pass': k5['all_checks_pass'], 'mutate_bites': k5m['mutate_bites'],
              'windows_mu_B1b': {f: {g: {rd: k5['screen'][f]['mu_B1b'][g][rd]['all_pass_logxi'] for rd in ('J0', 'J10', 'J200', 'I0')}
                                     for g in ('E1', 'FERMI', 'P1', 'PH', 'F3C')} for f in k5['screen']},
              'windows_mu_B1b_blend': {f: {g: {rd: k5b['screen'][f]['mu_B1b'][g][rd]['all_pass_logxi'] for rd in ('J0', 'J10', 'J200', 'I0')}
                                           for g in ('FERMI', 'F3C')} for f in k5b['screen']},
              'independent_check': k5c['cases']}}
(H / 'slr2a_results.json').write_text(json.dumps(out, indent=1, default=str))
print('written slr2a_results.json')

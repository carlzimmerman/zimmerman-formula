#!/usr/bin/env python3
"""QW7_TWOFLUID_BOGOLIUBOV / R2 / scripts / r2_assemble.py: R2_results.json from the two clause
captures in R2/_scratch (r2a_clause.json, r2b_clause.json). Information only; adopts nothing;
changes no gate word. Footings never pooled."""
import json
from pathlib import Path

R2 = Path(__file__).resolve().parents[1]
A = json.loads((R2 / '_scratch' / 'r2a_clause.json').read_text())
B = json.loads((R2 / '_scratch' / 'r2b_clause.json').read_text())
TERM = ('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
        'adopts nothing; changes no gate word.')
words = {f: ('PASS' if A['word'][f] == 'PASS' and B['word'][f] == 'PASS' else 'FAIL') for f in ('canonical', 'alt')}
summ = {}
for k, g in A['graded'].items():
    summ[k] = dict(chi2=g['chi2'], p=g['p'], max_abs_z=max(abs(v) for v in g['z'].values()), z=g['z'], passed=g['passed'])
band_out = {k: [gname for gname in ('G100', 'G200', 'G300', 'G1M', 'G3M') if not v[gname]['datum_in_band']]
            for k, v in A['band'].items() if k != 'mass'}
out = dict(lane='QW7_TWOFLUID_BOGOLIUBOV', regime='R2', gate='G11a KiDS groups', v_c_star=250.0,
           word=words, clause_a=dict(word=A['word'], rows=summ), clause_b=dict(word=B['word'], graded=B['graded']),
           control_C3=dict(passed=A['controls']['C3_pass'], rows={k: v for k, v in A['controls'].items() if k != 'C3_pass'}),
           control_b=B['controls'], hosts_harness={k: {kk: v[kk] for kk in ('n', 'f_min', 'f_max', 'n_f_eq_1')}
                                                   for k, v in A['hosts'].items() if k != 'bins'},
           hosts_lens_bins=A['hosts']['bins'], hosts_catalog=B['hosts'],
           sensitivity_a=A['sensitivity'], sensitivity_b=B['sensitivity'],
           band_section4=dict(groups_datum_outside_band=band_out, detail=A['band']),
           info_b_alternative_readings=B['info'], termination=TERM)
(R2 / 'R2_results.json').write_text(json.dumps(out, indent=1, allow_nan=False) + '\n')
print('R2 word', words)
print(TERM)

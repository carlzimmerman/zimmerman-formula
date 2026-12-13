#!/usr/bin/env python3
"""QW5_LENS_Q2 · merge the lens run and the twins/controls run into QW5_LENS_Q2_results.json.

Reads QW5LQ_lens.json and QW5LQ_twins.json; prints the verdict line and the key numbers; writes
QW5_LENS_Q2_results.json.  No number is recomputed here; this is a packaging step.

Run: python3 -B scripts/qw5lq_merge.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
LANE = HERE.parent
LOG = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


lens = json.loads((LANE / 'QW5LQ_lens.json').read_text())
twins = json.loads((LANE / 'QW5LQ_twins.json').read_text())
checks = dict(lens['checks'])
checks.update(dict(twins=bool(twins['ok']), twins_caught=twins['twins_caught'],
                   controls_pass=twins['controls_pass']))
words = dict(
    prediction='PREDICTION COMPUTED + COMPARISON',
    slacs='FAIL in all twelve (six cells x two IMFs) cells; see P1',
    xcop='GAP in all six cells; see P5',
    dilemma=lens['P6']['verdict'],
    open_='the cluster-mass member (X-COP is a PORT), the central charge below 0.12 x_ta as a record input, the mu ladder below MKV1')

OUT = dict(lane='QW5_LENS_Q2', wave='2026-12-12', criteria_commit=lens['criteria_commit'],
           brief='qwen_4_push/AGENTS_2026_12_11/BRIEF.md', question=lens['question'],
           words=words, checks=checks, geometry=lens['geometry'], constants=lens['constants'],
           member=lens['member'], A0=lens['A0'], A1=lens['A1'], A2=lens['A2'], A3=lens['A3'],
           A4=lens['A4'], B=lens['B'], P1=lens['P1'], P2=lens['P2'], P3=lens['P3'], P4=lens['P4'],
           P5=lens['P5'], P6=lens['P6'], S1=lens['S1'], S1_documented=lens['S1_documented'],
           twins=twins['tally'], twins_ok=bool(twins['ok']), kappa_bg=lens['kappa_bg'],
           seconds=dict(lens=lens['seconds'], peak_rss_MB=lens['peak_rss_MB'], twins=twins['seconds']),
           termination='qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.',
           note='Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. '
                'Footings never pooled.')

P('=' * 118)
P('QW5_LENS_Q2  MERGE')
P('=' * 118)
P('checks: %s' % ' '.join('%s=%s' % (k, ('PASS' if v else 'FAIL') if isinstance(v, bool) else v)
                          for k, v in checks.items() if k in ('A0', 'A1', 'A2', 'A3', 'A4', 'B')))
P('twins caught %d/4 ; controls pass %d/5 -> %s' % (twins['twins_caught'], twins['controls_pass'],
                                                   'OK' if twins['ok'] else 'LANE STOPS'))
P('P1 words: %s' % ' '.join('%s=%s' % (k, v['word']) for k, v in lens['P1'].items()))
P('P6 verdict: %s' % lens['P6']['verdict'])
P('SLACS f_DM(<R_E), canonical|Chabrier: F2K34 %.6f vs q2=0 %.6f vs data %.3f (lift %+.6f, gap closed %.4f%%)'
  % (lens['P1']['c|canonical|Chabrier']['median'], lens['P1']['c|canonical|Chabrier']['baseline'],
     0.605, lens['P1']['c|canonical|Chabrier']['lift'],
     100.0 * lens['P1']['c|canonical|Chabrier']['gap_fraction']))
P('SLACS f_DM(<R_E), canonical|Salpeter: F2K34 %.6f vs q2=0 %.6f vs data %.3f (lift %+.6f)'
  % (lens['P1']['c|canonical|Salpeter']['median'], lens['P1']['c|canonical|Salpeter']['baseline'],
     0.310, lens['P1']['c|canonical|Salpeter']['lift']))
P('X-COP R_member: canonical %.4f vs frozen 1.6448 (baseline %.4f) ; alt %.4f vs 1.5153 (baseline %.4f)'
  % (lens['P5']['c|canonical']['median_R_member'], lens['P5']['c|canonical']['baseline_median'],
     lens['P5']['c|alt']['median_R_member'], lens['P5']['c|alt']['baseline_median']))
P('S1 deep q2 = -0.05: canonical|Chabrier %.6f (witness %.6f) ; documented %s'
  % (lens['S1']['c|canonical']['P1|Chabrier']['median'],
     lens['S1']['c|canonical']['P1|Chabrier']['witness'], lens['S1_documented']))
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
(LANE / 'QW5_LENS_Q2_results.json').write_text(json.dumps(OUT, indent=1, default=float) + '\n')
(LANE / 'QW5LQ_MERGE.out').write_text('\n'.join(LOG) + '\n')
print('written QW5_LENS_Q2_results.json and QW5LQ_MERGE.out')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

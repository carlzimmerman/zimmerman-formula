#!/usr/bin/env python3
"""QW5_MEMBER_VS_LENS  merge: assemble QW5_MEMBER_VS_LENS_results.json from the three run parts.

Reads QW5MVL_member.json, QW5MVL_slacs.json, QW5MVL_xcop.json and QW5MVL_twins.json (all written by the
committed scripts of this lane), prints the result summary QW5MVL_MERGE.out, and writes the lane's single
results file.  Nothing is recomputed here; every number is carried from the part that printed it.

Run: python3 -B scripts/qw5mvl_merge.py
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


def load(name):
    p = LANE / name
    if not p.exists():
        raise SystemExit(f'missing {name}: run the part scripts first')
    return json.loads(p.read_text())


M = load('QW5MVL_member.json')
S = load('QW5MVL_slacs.json')
X = load('QW5MVL_xcop.json')
T = load('QW5MVL_twins.json')

P('=' * 110)
P('QW5_MEMBER_VS_LENS  result merge')
P('=' * 110)
P('part checks: member A0a-anchors %s, A0a-Q_profile %s, A0b %s, A1 %s, A2 %s, A3 %s, P3 %s, P4 %s'
  % (M['A0a_anchors_pass'], M['A0a_qprofile_pass'], M['A0_pass'], M['A1_pass'], M['A2_pass'], M['A3_pass'],
     M['P3_pass'], M['P4_pass']))
P('             slacs A4 %s, A5 %s ; xcop P5 %s ; twins %d/%d caught, controls %d/%d pass'
  % (S['data']['A4_pass'], S['A5_pass'], ' '.join(f'{k}->{v["word"]}' for k, v in X['P5'].items()),
     T['twins_caught'], len(T['tally']['twins']), T['controls_pass'], len(T['tally']['controls'])))
P('')
P('THE MEMBER\'S f_DM(<R_E) (SLACS, 70 lenses, point-baryon record estimator) vs the frozen data:')
P('  %-10s %-9s %-14s %-14s %-10s %-9s %-9s %s' % ('footing', 'IMF', 'member median', 'record (Mph)', 'SLX1', 'data', 'f/obs', 'word'))
tab = {}
for k, v in S['P1'].items():
    f, imf = k.split('|')
    tab[k] = dict(member=v['member_median'], member_16=v['member_16'], member_84=v['member_84'],
                  record=v.get('record_same_estimator'), slx1=v['fpred_record_SLX1'], obs=v['obs'],
                  gap=v['gap'], f_over_obs=v['f_over_obs'], word=v['word'],
                  port_11p3=v.get('port_11p3_median'), port_ratio=v.get('port_ratio'),
                  member_over_record=v.get('member_over_record'))
    P('  %-10s %-9s %-14.6f %-14.6f %-10.4f %-9.3f %-9.4f %s'
      % (f, imf, v['member_median'], v.get('record_same_estimator', float('nan')),
         v['fpred_record_SLX1'], v['obs'], v['f_over_obs'], v['word']))
P('')
P('THE MEMBER AT THE X-COP R500 LINE (port; frozen rule):')
for f, v in X['P5'].items():
    P('  %-10s median R_member = %.4f vs frozen R = %.4f (rel %.4f) -> %s ; R_member/R_data = %.4f ;'
      ' M_req median %.3e Msun' % (f, v['median_R_member'], v['frozen_R'], v['rel'], v['word'],
                                    v['median_R_over_data'], v['median_Mreq_Msun']))
P('')
P('WHAT THE MEMBER DOES NOT CHANGE: above u_m = 0.20 x_ta the member\'s charge is the record\'s and every')
P('  derived observable agrees to the measured worst (P3): %s'
  % ' '.join('%s %.1e' % (k, max(v['worst']['DS'], v['worst']['kap'], v['worst']['fDM'])) for k, v in M['P3'].items()))
P('WHAT IT DOES CHANGE: inside u_m the central charge is a hole; f_member/f_record at 0.02/0.05/0.10/0.12 x_ta:')
for k, v in M['P4'].items():
    rr = [r['ratio'] for r in v['rows'] if r['frac'] in (0.02, 0.05, 0.10, 0.12)]
    P('  %-12s %s' % (k, ' '.join('%.3e' % r for r in rr)))
P('')
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')

slacs_words = {k: v['word'] for k, v in S['P1'].items()}
OUT = dict(lane='QW5_MEMBER_VS_LENS', wave='2026-12-12', brief='qwen_4_push/AGENTS_2026_12_11/BRIEF.md',
           criteria_commit='19349cbf6b',
           question='the first full carrier member (QW5_INNER_MATCH 0ee9ada7cc) taken to the record\'s lensing'
                    ' estimator: its own DeltaSigma(R), kappa(R), f_DM(<R), with the same-Lambda background'
                    ' subtraction, against the frozen SLACS (Chabrier/Salpeter) and X-COP R500 facts',
           words=dict(prediction='PREDICTION COMPUTED', slacs=slacs_words,
                      slacs_gap_points={k: round(v['gap'], 6) for k, v in S['P1'].items()},
                      xcop={k: v['word'] for k, v in X['P5'].items()},
                      unchanged='PROVED (scope): above u_m the member charge is the record charge, P3 <= 1e-9',
                      changed='the central charge is a hole (q2 = 0); f_member/f_record << 1 below u_m',
                      open_='the cluster-mass member (the record has no cell above log10 M_b = 13.0); the'
                            ' q2 < 0 inner families outside the frozen degree-7 construction; the central'
                            ' charge profile below 0.12 x_ta as a record input'),
           checks=dict(member={k: M[k] for k in ('A0a_anchors_pass', 'A0a_qprofile_pass', 'A0_pass', 'A1_pass',
                                                 'A2_pass', 'A3_pass', 'P3_pass', 'P4_pass')},
                       slacs=dict(A4=S['data']['A4_pass'], A5=S['A5_pass']),
                       xcop={k: v['word'] for k, v in X['P5'].items()},
                       twins=dict(caught=T['twins_caught'], controls_pass=T['controls_pass'],
                                  tally=T['tally'])),
           geometry=M['geometry'], constants=M['constants'],
           member=dict(cells={k: dict(v['meta'], band_dev=v['A1']['band_dev'], qratio_max=v['A1']['qratio_max'])
                              for k, v in M['cells'].items()},
                       A0a=M['A0a']),
           P2={k: v for k, v in M['P2'].items()},
           P3=M['P3'], P4=M['P4'],
           SLACS=dict(data=S['data'], f_DM=tab, per_lens_n=len(S['per_lens'])),
           XCOP=dict(frozen_R=X['frozen_R'], qmax_inner_overdensity=X['qmax_inner_overdensity'], P5=X['P5']),
           twins=T['tally'],
           files=['FROZEN_CRITERIA.md', 'REPORT.md', 'DEPARTURES.md', 'SOURCES.md',
                  'scripts/qw5mvl_common.py', 'scripts/qw5mvl_member.py', 'scripts/qw5mvl_slacs.py',
                  'scripts/qw5mvl_xcop.py', 'scripts/qw5mvl_twins.py', 'scripts/qw5mvl_merge.py',
                  'QW5MVL_MEMBER.out', 'QW5MVL_SLACS.out', 'QW5MVL_XCOP.out', 'QW5MVL_TWINS.out',
                  'QW5MVL_MERGE.out', 'QW5_MEMBER_VS_LENS_results.json',
                  'twins/T1_drop_lambda.py', 'twins/T2_flip_lambda.py', 'twins/T3_salpeter_for_chabrier.py',
                  'twins/T4_local_3d.py', 'twins/T5_carrier_for_charge.py',
                  'twins/controls/C1_construction.py', 'twins/controls/C2_projection.py',
                  'twins/controls/C3_lambda_background.py', 'twins/controls/C4_data_read.py'],
           note='Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED;'
                ' footings never pooled. No network; no fabricated number; every value is printed by the'
                ' committed scripts.')
(LANE / 'QW5_MEMBER_VS_LENS_results.json').write_text(json.dumps(OUT, indent=1, default=float) + '\n')
(LANE / 'QW5MVL_MERGE.out').write_text('\n'.join(LOG) + '\n')
print('written QW5_MEMBER_VS_LENS_results.json and QW5MVL_MERGE.out')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

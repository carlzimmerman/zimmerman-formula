#!/usr/bin/env python3
"""Merge R3_results.json and R5_results.json into R35_results.json (summary + words).
Run from R35/: python3 -B scripts/r35_merge.py > r35_merge.out
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
from pathlib import Path
R35 = Path(__file__).resolve().parent.parent
r3 = json.loads((R35 / 'R3_results.json').read_text())
r5 = json.loads((R35 / 'R5_results.json').read_text())
P = 'primary(own logMs, z=0.3)'
summ = dict(lane='QW7_TWOFLUID_BOGOLIUBOV', part='R35 (R3 SLACS, R5 Milky Way, C5, section-4 bands)',
            criteria='FROZEN_CRITERIA.md (193658b5ff)', vc_star=250.0,
            R3=dict(word=r3['R3_word'], footings={}), R5=dict(word=r5['R5_word'], footings={},
                                                           vvir_km_s=r5['meta']['vvir_km_s']))
for f in ('canonical', 'alt'):
    v = r3['footings'][f]['variants'][P]
    s = r3['footings'][f]['at_vc_star']
    summ['R3']['footings'][f] = dict(word=r3['footings'][f]['word_at_vc_star'], median_fS=s['med_S'],
                                     fC_mapped=s['med_C'], f_norm_median=s['f_norm_med'],
                                     f_norm_range=[s['f_norm_min'], s['f_norm_max']], vvir=v['vvir'],
                                     control_f0=dict(median=v['base_committed_med'], record=r3['footings'][f]['comparators']['base_S'],
                                                     pass_=r3['footings'][f]['control_f0']),
                                     band_median_fS=[v['band']['f1'], v['band']['f0']],
                                     sens=[dict(vc=x['vc'], f_norm_med=x['f_norm_med'], med_S=x['med_S'],
                                                med_C=x['med_C'], pass_=x['pass_']) for x in v['sens']])
    g = r5['footings'][f]
    summ['R5']['footings'][f] = dict(word=g['word_at_vc_star'], f_norm=g['at_vc_star']['f'], kz=g['at_vc_star']['kz'],
                                     kz_pass=g['at_vc_star']['kz_pass'], vc=g['at_vc_star']['vc'],
                                     vc_pass=g['at_vc_star']['vc_pass'], lfl1_band=g['lfl1_band'], Mdtot=g['Mdtot'],
                                     C5=g['C5'], band=g['band'],
                                     sens=[dict(vc=x['vc_kms'], f_norm=x['f'], kz=x['kz'], vc_pass=x['vc_pass'],
                                                pass_=x['pass_']) for x in g['sens']])
(R35 / 'R35_results.json').write_text(json.dumps(summ, indent=1, default=float))
print('R3 word %s ; R5 word %s' % (summ['R3']['word'], summ['R5']['word']))
for f in ('canonical', 'alt'):
    a, b = summ['R3']['footings'][f], summ['R5']['footings'][f]
    print('[%s] R3 median f_S %.5f f_C %.5f f_norm med %.4f -> %s ; R5 f_norm %.4f K_z %.3f V_c-in-band %s -> %s ; C5 %s'
          % (f, a['median_fS'], a['fC_mapped'], a['f_norm_median'], a['word'], b['f_norm'], b['kz'], b['vc_pass'],
             b['word'], 'PASS' if b['C5']['pass_'] else 'FAIL'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')

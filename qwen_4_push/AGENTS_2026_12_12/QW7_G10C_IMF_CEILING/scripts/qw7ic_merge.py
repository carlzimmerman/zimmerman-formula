#!/usr/bin/env python3
"""QW7_G10C_IMF_CEILING - merge the four captures into the committed results JSON.

Reads  _scratch/controls.json, _scratch/ceiling.json, _scratch/twins.json (written by the three
scripts in this folder) and writes QW7_G10C_IMF_CEILING_results.json.  No number is invented here:
every field is copied from a capture that a committed script printed.

Run from the lane folder:  python3 scripts/qw7ic_merge.py > QW7IC_MERGE.out
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
LANE = HERE.parent
SC = LANE / '_scratch'

ctl = json.loads((SC / 'controls.json').read_text())
cei = json.loads((SC / 'ceiling.json').read_text())
twi = json.loads((SC / 'twins.json').read_text())

OUT = dict(
    lane='QW7_G10C_IMF_CEILING', wave='2026-12-12',
    criteria='qwen_4_push/AGENTS_2026_12_12/QW7_G10C_IMF_CEILING/FROZEN_CRITERIA.md (commit 48a280b3f8, repair d50ab10648)',
    kappa=0.5, share_5p41=5.41, Lstar='FITTED', footings_pooled=False, adoption='none', gate_word_moved='none',
    question='recompute the G10c central-dark-fraction ceiling in ONE IMF (Salpeter) and decide whether the '
             'record\'s proved-impossible claim stands',
    word=cei['verdict']['word'],
    numbers=dict(
        target_salpeter=0.310, target_chabrier=0.605, identity_target=0.6057142857142858,
        identity_floor=0.4285714285714286, budget_bound=5.41 / 6.41,
        qw6_salpeter_S={'canonical': 0.1993233247136248, 'alt': 0.22365091819092262},
        qw6_salpeter_AC_z4={'canonical': 0.2503322531479928, 'alt': 0.26912843264829955},
        qw6_chabrier_S={'canonical': 0.2760623635467866, 'alt': 0.30477638825728637},
        member={'canonical|chabrier': 0.010964083995912817, 'alt|chabrier': 0.0114243337,
                'canonical|salpeter': 0.006248839643633165, 'alt|salpeter': 0.0065124645},
        f1_record_scale_salpeter={k: cei['f1_record_scale'][k]['f_salpeter'] for k in cei['f1_record_scale']},
        f1_record_scale_chabrier={k: cei['f1_record_scale'][k]['f_chabrier'] for k in cei['f1_record_scale']},
        class_max_salpeter=cei['verdict']['class_max']['salpeter'],
        class_max_chabrier=cei['verdict']['class_max']['chabrier'],
        class_max_at=cei['verdict']['class_max']['at'],
        C_salpeter={'canonical': cei['verdict']['C_salpeter_max'], 'alt': 0.3055944332},
        C_chabrier={'canonical': 0.4191020549, 'alt': 0.4229103769},
        identity_image_of_C={'canonical': 0.60122, 'alt': 0.60320},
        quoted_pair={'f_chabrier': 0.4188649580, 'f_salpeter': 0.3019427265,
                     'residual_A': cei['verdict']['quote_residual_A'],
                     'identity_conversion_of_41_89': -0.01692,
                     'identity_conversion_of_50_31': 0.13043},
    ),
    controls=dict(rows=ctl.get('rows', []), k3=ctl['k3'], k4_worst=ctl['k4_worst'], all_ok=ctl['all_ok'],
                  n_pass=sum(1 for r in ctl.get('rows', []) if r['word'] == 'PASS'), n_rows=len(ctl.get('rows', []))),
    f1_record_scale=cei['f1_record_scale'],
    scale_scan=cei['scale_scan'],
    scale_sensitivity=cei['scale_sensitivity'],
    identity_pairs=cei['identity_pairs'],
    aperture_bound=cei['aperture_bound'],
    ceilings=cei['verdict'],
    twins=twi['twins'], twin_controls=twi['controls'], twins_all_ok=twi['all_ok'],
    no_gate_word=('this lane grades the SLACS half of G10c only; QW6_GATE_SCOPE (fca8f30938) records G10c\'s '
                  'deciding numbers as the HUD endpoints, so no ceiling computed here can move G10c\'s word'),
)
(LANE / 'QW7_G10C_IMF_CEILING_results.json').write_text(json.dumps(OUT, indent=1, default=float))

print('=' * 112)
print('QW7_G10C_IMF_CEILING  ·  merge')
print('=' * 112)
print('  controls: %d/%d PASS (all_ok %s) ; astra re-run worst diff %.2e ; lane-vs-astra projector worst %.2e'
      % (OUT['controls']['n_pass'], OUT['controls']['n_rows'], OUT['controls']['all_ok'],
         ctl['k3']['worst'], ctl['k4_worst']))
print('  twins: %d/3 caught ; twin controls: %d/4 pass ; all_ok %s'
      % (sum(1 for v in twi['twins'].values() if v['ok']), sum(1 for v in twi['controls'].values() if v['ok']),
         twi['all_ok']))
print('  K1 arms: S %.5f/%.5f Salpeter ; AC z4 %.5f/%.5f Salpeter ; Chabrier S %.5f/%.5f'
      % (0.1993233247136248, 0.22365091819092262, 0.2503322531479928, 0.26912843264829955,
         0.2760623635467866, 0.30477638825728637))
print('  member: %.4f%% / %.4f%% Chabrier (can/alt) ; %.4f%% / %.4f%% Salpeter'
      % (100 * 0.010964083995912817, 100 * 0.0114243337, 100 * 0.006248839643633165, 100 * 0.0065124645))
print('  f = 1 at the record scale: Salpeter max %.5f (can) / %.5f (alt) ; Chabrier %.5f / %.5f'
      % (max(cei['f1_record_scale'][k]['f_salpeter'] for k in cei['f1_record_scale'] if k.endswith('canonical')),
         max(cei['f1_record_scale'][k]['f_salpeter'] for k in cei['f1_record_scale'] if k.endswith('alt')),
         max(cei['f1_record_scale'][k]['f_chabrier'] for k in cei['f1_record_scale'] if k.endswith('canonical')),
         max(cei['f1_record_scale'][k]['f_chabrier'] for k in cei['f1_record_scale'] if k.endswith('alt'))))
print('  class maximum over admissible deposition scales: Salpeter %.5f / %.5f ; Chabrier %.5f / %.5f'
      % (cei['verdict']['class_max']['salpeter']['canonical'], cei['verdict']['class_max']['salpeter']['alt'],
         cei['verdict']['class_max']['chabrier']['canonical'], cei['verdict']['class_max']['chabrier']['alt']))
print('  quoted pair residual_A %+0.5f -> %s ; identity conversion of 41.89%% -> %+0.5f'
      % (cei['verdict']['quote_residual_A'], 'INCONSISTENT' if cei['verdict']['quote_inconsistent'] else 'CONSISTENT',
         -0.01692))
print('  WORD: %s' % OUT['word'])
print('  written: %s (%d bytes)' % (LANE / 'QW7_G10C_IMF_CEILING_results.json',
                                   (LANE / 'QW7_G10C_IMF_CEILING_results.json').stat().st_size))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(0 if (ctl['all_ok'] and twi['all_ok']) else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

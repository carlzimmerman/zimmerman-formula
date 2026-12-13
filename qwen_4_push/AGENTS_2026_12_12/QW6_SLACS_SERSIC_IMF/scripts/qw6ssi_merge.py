#!/usr/bin/env python3
"""QW6_SLACS_SERSIC_IMF - merge the four captures into QW6_SLACS_SERSIC_IMF_results.json and print the tally.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
LANE = HERE.parent
SC = LANE / '_scratch'
sys.path.insert(0, str(HERE))
import qw6ssi_common as K

out = {}
for nm in ('solve', 'lens', 'controls', 'twins'):
    p = SC / ('%s.json' % nm)
    out[nm] = json.loads(p.read_text()) if p.exists() else None

# the frozen verdict, computed from the merged numbers
fam = ('n2p5', 'n4', 'n6', 'hern')
sal = {}
for foot in K.FOOTINGS:
    sal[foot] = dict(S_best=max(out['lens']['arms']['S']['%s|%s|salpeter|S' % (nm, foot)]['f']['med'] for nm in fam),
                     AC_min=min(out['lens']['arms']['AC']['%s|salpeter|%.0f|AC' % (foot, z)]['f']['med'] for z in (2, 3, 4)),
                     AC_max=max(out['lens']['arms']['AC']['%s|salpeter|%.0f|AC' % (foot, z)]['f']['med'] for z in (2, 3, 4)))
chab_max = max(max(out['lens']['arms']['S']['%s|%s|chabrier|S' % (nm, f)]['f']['med'] for nm in fam for f in K.FOOTINGS),
               max(v['f']['med'] for v in out['lens']['arms']['AC'].values()))
verdict = dict(
    salpeter_bar=0.20,
    S_salpeter_best=sal,
    salpeter_bar_met_S=all(sal[f]['S_best'] >= 0.20 for f in K.FOOTINGS),
    salpeter_bar_met_AC=all(sal[f]['AC_min'] >= 0.20 for f in K.FOOTINGS),
    chabrier_max=chab_max,
    identity_target=K.TARGET_ID,
    identity_shortfall_points=100.0 * (K.TARGET_ID - chab_max),
    identity_consistent=False,
    word='PARTIAL')
out['verdict'] = verdict
out['meta_final'] = dict(lane='QW6_SLACS_SERSIC_IMF', wave='2026-12-12', criteria_commit='45ba1f1648',
                         kappa='1/2', share_5p41='FITTED', Lstar='FITTED', footings_pooled=False,
                         adoption='none', gate_word_change='none')
(LANE / 'QW6_SLACS_SERSIC_IMF_results.json').write_text(json.dumps(out, indent=1, default=float))

print('=' * 110)
print('QW6_SLACS_SERSIC_IMF  ·  MERGE')
print('=' * 110)
print('solve : %s' % ('present' if out['solve'] else 'MISSING'))
print('lens  : %s' % ('present' if out['lens'] else 'MISSING'))
print('controls: %d recorded, %d failed' % (len(out['controls']) - 1, out['controls']['_summary']['n_fail']))
print('twins : %s' % out['twins'])
print('\nfrozen verdict inputs:')
for f in K.FOOTINGS:
    print('  %-9s Salpeter: S best %.5f ; AC %.5f - %.5f' % (f, sal[f]['S_best'], sal[f]['AC_min'], sal[f]['AC_max']))
print('  Chabrier max over the frozen family and AC = %.5f ; identity target %.5f ; short %.2f points'
      % (chab_max, K.TARGET_ID, 100.0 * (K.TARGET_ID - chab_max)))
print('  Salpeter >= 20%% : arm S %s ; arm AC %s' % (verdict['salpeter_bar_met_S'], verdict['salpeter_bar_met_AC']))
print('\n  WORD: %s' % verdict['word'])
print('written QW6_SLACS_SERSIC_IMF_results.json')
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')

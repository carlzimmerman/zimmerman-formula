#!/usr/bin/env python3
"""QW5_G11A_WITNESS / scripts/qw5gw_assemble.py — the mechanical verdict.

Reads QW5GW_SCORE.json, QW5GW_MEMBER.json, QW5GW_FLUX.json and QW5GW_TWINS.json, applies the
FROZEN_CRITERIA decision table (COMBINED PRESCRIPTION / INCOMPATIBILITY / OPEN with K1-K3),
and writes QW5_G11A_WITNESS_results.json and QW5GW_ASSEMBLE.out.

Run: python3 -B scripts/qw5gw_assemble.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import json
import time
from pathlib import Path

LANE = Path(__file__).resolve().parent.parent
T0 = time.time()
LOG = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


SC = json.loads((LANE / 'QW5GW_SCORE.json').read_text())
MB = json.loads((LANE / 'QW5GW_MEMBER.json').read_text())
FL = json.loads((LANE / 'QW5GW_FLUX.json').read_text())
TW = json.loads((LANE / 'QW5GW_TWINS.json').read_text())

C1 = bool(SC['C1']['passed'])
C2 = bool(SC['C2']['passed'])
C3 = bool(MB['C3']['passed'])
C4 = bool(MB['C4']['passed'])
C5 = bool(MB['C5']['passed'])
C6 = bool(FL['C6']['passed'])
conds = dict(C1=C1, C2=C2, C3=C3, C4=C4, C5=C5, C6=C6)

# ---- the three frozen conflict pairs (FROZEN_CRITERIA section 4) -------------------------
ceiling = SC['C2']['supply']['m_ceiling']
m_pass = SC['C2']['supply']['m_min_fixed']
K1 = {f: dict(m_pass=m_pass[f], ceiling=ceiling, ratio=m_pass[f] / ceiling,
              fires=bool(m_pass[f] > ceiling)) for f in ('canonical', 'alt')}
K1['m090'] = dict(m=0.90, ceiling=ceiling, ratio=0.90 / ceiling, fires=bool(0.90 > ceiling),
                  demand_over_supply=SC['C2']['demand_m090'] / SC['C2']['supply']['A'],
                  fraction_serviceable=SC['C2']['supply']['m90_fraction'])
K1['fires'] = any(K1[f]['fires'] for f in ('canonical', 'alt')) or K1['m090']['fires']
K2 = {}
for f in ('canonical', 'alt'):
    q_r3 = MB['C4']['%s|%s' % ({'canonical': 'c', 'alt': 'c'}[f], f)]['Q_req_Msun']
    q_fold = MB['C5']['%s|%s' % ({'canonical': 'c', 'alt': 'c'}[f], f)]['Qreq_fold_Msun']
    K2[f] = dict(Q_req_R3_Msun=q_r3, Q_req_fold_Msun=q_fold, fires=bool(q_r3 > 0 and q_fold <= 0),
                 C_law_R3=MB['C4']['%s|%s' % ({'canonical': 'c', 'alt': 'c'}[f], f)]['C_law_over_Mb'],
                 C_law_fold=MB['C5']['%s|%s' % ({'canonical': 'c', 'alt': 'c'}[f], f)]['C_law_fold_over_Mb'],
                 R3_over_Rfold=MB['C5']['%s|%s' % ({'canonical': 'c', 'alt': 'c'}[f], f)]['R3_over_Rfold'])
K2['fires'] = any(K2[f]['fires'] for f in ('canonical', 'alt'))
K3 = {}
for f in ('canonical', 'alt'):
    k = '%s|%s' % ({'canonical': 'c', 'alt': 'c'}[f], f)
    K3[f] = dict(debit_Mb=MB['C3'][k]['debit_Mb'], donor_stock_Mb=MB['C3'][k]['donor_stock_Mb'],
                 overdraft_Mb=MB['C3'][k]['overdraft_Mb'],
                 fires=bool(MB['C3'][k]['debit_Mb'] > MB['C3'][k]['donor_stock_Mb']))
K3['fires'] = any(K3[f]['fires'] for f in ('canonical', 'alt'))

pairs = dict(K1=bool(K1['fires']), K2=bool(K2['fires']), K3=bool(K3['fires']))
all_pass = all(conds.values())
any_pair = any(pairs.values())

if all_pass:
    word = 'COMBINED PRESCRIPTION'
elif any_pair:
    word = 'INCOMPATIBILITY'
else:
    word = 'OPEN'

first_kill = next((k for k in ('K1', 'K2', 'K3') if pairs[k]), None)

P('=' * 100)
P('QW5_G11A_WITNESS  the mechanical assembly')
P('=' * 100)
P('conditions: ' + ' '.join('%s=%s' % (k, 'PASS' if v else 'FAIL') for k, v in conds.items()))
P('')
P('K1 (C1 vs C2):')
for f in ('canonical', 'alt'):
    P('   %-9s m_pass(fixed shape) %.6f vs ceiling %.5f -> %.4fx over -> %s'
      % (f, K1[f]['m_pass'], K1[f]['ceiling'], K1[f]['ratio'],
         'FIRES' if K1[f]['fires'] else 'silent'))
P('   m = 0.90 vs ceiling %.5f -> %.4fx over; demand/supply %.6f; fraction serviceable %.5f'
  % (K1['m090']['ceiling'], K1['m090']['ratio'], K1['m090']['demand_over_supply'],
     K1['m090']['fraction_serviceable']))
P('K2 (C4 vs C5):')
for f in ('canonical', 'alt'):
    P('   %-9s Q_req(R3) %.4e vs Q_req(fold) %.4e M_sun; C_law R3 %.4f vs fold %.6f;'
      ' R3/fold %.3f -> %s'
      % (f, K2[f]['Q_req_R3_Msun'], K2[f]['Q_req_fold_Msun'], K2[f]['C_law_R3'],
         K2[f]['C_law_fold'], K2[f]['R3_over_Rfold'], 'FIRES' if K2[f]['fires'] else 'silent'))
P('K3 (C1 vs C3):')
for f in ('canonical', 'alt'):
    P('   %-9s debit %.6f M_b vs donor stock %.3e M_b -> overdraft %.6f M_b -> %s'
      % (f, K3[f]['debit_Mb'], K3[f]['donor_stock_Mb'], K3[f]['overdraft_Mb'],
         'FIRES' if K3[f]['fires'] else 'silent'))
P('')
P('VERDICT WORD: %s' % word)
P('first kill (K1-K3 priority): %s' % (first_kill if first_kill else 'none'))

out = dict(
    lane='QW5_G11A_WITNESS', wave='2026-12-12',
    question='does ONE prescription exist that uses the carrier member as donor field, the record W1 '
             'population as recipients, the formation fold-tracking surface as moving surface, and '
             'dQ/dtau = 4 pi R^2 (N R\' - J_r) + S, satisfying C1-C6 on each footing?',
    word=word, first_kill=first_kill,
    conditions={k: ('PASS' if v else 'FAIL') for k, v in conds.items()},
    condition_detail=dict(
        C1=dict(passed=C1, rows=SC['C1']['rows'], member=SC['C1']['member'],
                note='CONTROLS: the six fitted W1 CENTRAL rows reproduced by the member\'s charge '
                     '(the record\'s own table), not evidence'),
        C2=dict(passed=C2, rows_m090=SC['C2']['rows_m090'], m_min=SC['C2']['m_min'],
                supply=SC['C2']['supply'], demand_m090=SC['C2']['demand_m090'],
                deficit_m090=SC['C2']['deficit_m090']),
        C3=dict(passed=C3, section=MB['C3']),
        C4=dict(passed=C4, section=MB['C4']),
        C5=dict(passed=C5, section=MB['C5']),
        C6=dict(passed=C6, section=FL['C6'])),
    pairs=dict(K1=K1, K2=K2, K3=K3),
    witnesses=dict(
        C1='c|canonical 70.5911 (p 1.853e-2, max|z| 1.6747) vs base 199.11175883 at m=0',
        C2='m=0.90: c|canonical PASS 72.0417, m|canonical FAIL 73.9693 (p 9.427e-3)',
        C3='ledger +59.486123673/-59.486123673 M_b, residual 2.842e-14; debit-shell density -2.405846e-07',
        C4='record charge at R3 9.396975 M_b (D 1.047799) vs member 8.155142 (D 0.909330) against C_law 8.9683',
        C5='fold 3.1368 kpc, C_law/M_b 0.104806, D_fold 0.093532; R3 86.53 kpc',
        C6='closed excursion 1.31e-12; one-sided bound 0.383210 M_b = 0.1077 Q_req'),
    twins=dict(all_fired=TW['twins_all_fired'], controls_all_passed=TW['controls_all_passed'],
               detail=TW),
    constants=dict(M_b_Msun=MB['MB_Msun'], chi2_max=SC['chi2_max'],
                   a0={'canonical': 9.3603e-11, 'alt': 1.1312e-10}),
    seconds=round(time.time() - T0, 1),
    _termination='qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; '
                 'footings never pooled; adopts nothing; changes no gate word.')
(LANE / 'QW5_G11A_WITNESS_results.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
P('')
P('written QW5_G11A_WITNESS_results.json')
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
OUT = LANE / 'QW5GW_ASSEMBLE.out'
OUT.write_text('\n'.join(LOG) + '\n')
('\n'.join(LOG) + '\n')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

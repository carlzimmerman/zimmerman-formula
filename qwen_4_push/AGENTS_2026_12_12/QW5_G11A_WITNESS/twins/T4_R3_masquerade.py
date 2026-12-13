#!/usr/bin/env python3
"""TWIN T4 (must FAIL on content): substitute the record's R_3 for the fold-tracking surface
and call it the fold surface.

The C5 surface-identity rule fires: the law's halo at R_3 is C_law/M_b = 8.9683 canonical /
9.8998 alt, at the fold 0.1048 / 2.3563 — a factor 85.6 / 4.2 apart, with Q_req positive at
R_3 (2.0006e11 / 2.5246e11 M_sun) and negative at the fold (-2.9833e11 / -1.7172e11).
A twin that passes means the criteria are wrong.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import qw5gw_common as K

ok = True
for foot in ('canonical', 'alt'):
    c_r3 = K.RULE6['C_law_over_Mb'][foot]
    c_fold = K.SURFACE['C_law_over_Mb'][foot]
    q_r3 = (c_r3 - K.RULE6['X_share']) * 10 ** K.LOGMB
    q_fold = K.SURFACE['Qreq_fold_Msun'][foot]
    same = abs(c_r3 / c_fold - 1.0) <= 1e-6 and (q_r3 > 0) == (q_fold > 0)
    ok &= same
    print('T4 R3 masquerade (%s): C_law/M_b R3 %.4f vs fold %.6f (ratio %.3f); '
          'Q_req R3 %.4e vs fold %.4e M_sun -> surfaces %s'
          % (foot, c_r3, c_fold, c_r3 / c_fold, q_r3, q_fold,
             'DIFFER, claim fires' if not same else 'identical (criteria wrong?)'))
print('T4 C5 rule: %s' % ('FAILED AS REQUIRED' if not ok else 'PASSED (criteria wrong?)'))

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

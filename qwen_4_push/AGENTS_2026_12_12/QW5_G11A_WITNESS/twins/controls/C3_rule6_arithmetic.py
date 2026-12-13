#!/usr/bin/env python3
"""CONTROL C3 (must PASS): the rule-6 arithmetic from the read-only record numbers —
Q_req = C_law - 5.41 M_b, P_patch = 59.5 M_b, D_3 = delivered/C_law.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))
import qw5gw_common as K

MB = 10.0 ** K.LOGMB
ok = True
for foot in ('canonical', 'alt'):
    c = K.RULE6['C_law_over_Mb'][foot]
    q = c - K.RULE6['X_share']
    q_msun = q * MB
    dev_q = abs(q_msun / K.RULE6['Q_req_Msun'][foot] - 1.0)
    p_patch = K.RULE6['P_patch_Msun']
    d3 = K.RULE6['delivered_Mb'][foot] / c
    dev_d = abs(d3 / K.RULE6['D3_frozen'][foot] - 1.0)
    hit = dev_q <= 1e-3 and dev_d <= 1e-3
    ok &= hit
    print('CONTROL C3 %-9s Q_req %.6f M_b = %.5e M_sun (record %.4e, rel %.1e); '
          'D_3 %.5f (record %.5f, rel %.1e); P_patch %.4e M_sun'
          % (foot, q, q_msun, K.RULE6['Q_req_Msun'][foot], dev_q, d3,
             K.RULE6['D3_frozen'][foot], dev_d, p_patch))
print('CONTROL C3: %s' % ('PASS' if ok else 'FAIL'))

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
